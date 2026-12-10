/*---------------------------------------------------------------------------*\
                        _   _ ____________ ___________    ______ ______ _    _
                       | | | ||  ___|  _  \_   _| ___ \   |  _  \|  ___| \  / |
  ___  _ __   ___ _ __ | |_| || |_  | | | | | | | |_/ /   | | | || |_  |  \/  |
 / _ \| '_ \ / _ \ '_ \|  _  ||  _| | | | | | | | ___ \---| | | ||  _| | |\/| |
| (_) | |_) |  __/ | | | | | || |   | |/ / _| |_| |_/ /---| |/ / | |___| |  | |
 \___/| .__/ \___|_| |_\_| |_/\_|   |___/  \___/\____/    |___/  |_____|_|  |_|
      | |                     H ybrid F ictitious D omain - I mmersed B oundary
      |_|                                        and D iscrete E lement M ethod
-------------------------------------------------------------------------------
License

    openHFDIB-DEM is licensed under the GNU LESSER GENERAL PUBLIC LICENSE (LGPL).

    Everyone is permitted to copy and distribute verbatim copies of this license
    document, but changing it is not allowed.

    This version of the GNU Lesser General Public License incorporates the terms
    and conditions of version 3 of the GNU General Public License, supplemented
    by the additional permissions listed below.

    You should have received a copy of the GNU Lesser General Public License
    along with openHFDIB. If not, see <http://www.gnu.org/licenses/lgpl.html>.

InNamspace
    Foam

Contributors
    Federico Municchi (2016),
    Martin Isoz (2019-*), Martin Kotouč Šourek (2019-*)
\*---------------------------------------------------------------------------*/
#include "openHFDIBDEM.H"
#include "polyMesh.H"
#include "fvCFD.H"
#include "fvMatrices.H"
#include "geometricOneField.H"

#include "interpolationCellPoint.H"
#include "interpolationCell.H"

#include "scalarMatrices.H"
#include "OFstream.H"
#include <iostream>
#include "defineExternVars.H"
#include "parameters.H"
#include "finiteWallGeometry.H"
#include "mathematicalConstants.H"

#define ORDER 2

#include <fstream>
#include <iomanip>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>

#include <array>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <initializer_list>
#include <iterator>
#include <locale>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>
#include <utility>
#include <vector>

namespace standardTcc
{

// Modified Voronoi bonds and the standard 4A, 5A, 6Z, 6A and 7A motifs.
constexpr double BOND_CUTOFF_FACTOR = 1.337;

enum Kind { FOUR_A, FIVE_A, SIX_Z, SIX_A, SEVEN_A, KIND_COUNT };
typedef long long BodyId;
typedef std::array<double, 3> Point;

inline int memberCount(Kind kind)
{
    static const int counts[] = {4, 5, 6, 6, 7};
    return counts[kind];
}

inline const char* name(Kind kind)
{
    static const char* const names[] = {"4A", "5A", "6Z", "6A", "7A"};
    return names[kind];
}

struct Particle
{
    BodyId id;
    Point point;
};

struct Motif
{
    Kind kind;
    std::array<BodyId, 7> ids; // Ascending member IDs, followed by zero padding.
    bool operator<(const Motif& other) const
    {
        return kind < other.kind || (kind == other.kind && ids < other.ids);
    }
};
typedef std::set<Motif> Motifs;

namespace detail
{

typedef std::vector<int> Neighbors;
typedef std::vector<Neighbors> Graph;
typedef std::array<long long, 3> Cell;

struct CellHash
{
    std::size_t operator()(const Cell& cell) const
    {
        std::size_t seed = 0;
        for (auto coordinate : cell)
        {
            seed ^= std::hash<long long>()(coordinate) + 0x9e3779b9U
                + (seed << 6) + (seed >> 2);
        }
        return seed;
    }
};

inline Point difference(const Point& a, const Point& b)
{
    return {{a[0] - b[0], a[1] - b[1], a[2] - b[2]}};
}

inline double dotProduct(const Point& a, const Point& b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

struct Candidate
{
    double squared;
    int index;
    Point delta;
};

typedef std::array<int, 2> BondPair;
typedef std::vector<std::vector<Candidate> > CandidateLists;

inline double checkedSquaredCutoff(double cutoff)
{
    const double squared = cutoff * cutoff;
    if (!(cutoff > 0 && squared > 0 && std::isfinite(squared)))
        throw std::invalid_argument("TCC cutoff must be positive and finite");
    return squared;
}

inline void findPairs(const std::vector<Particle>& particles, double radius,
                      std::vector<BondPair>& pairs)
{
    const double radiusSquared = checkedSquaredCutoff(radius);
    const int n = static_cast<int>(particles.size());
    pairs.clear();
    std::unordered_map<Cell, Neighbors, CellHash> cells;
    cells.reserve(n);
    for (int i = 0; i < n; ++i)
    {
        const Point& p = particles[i].point;
        Cell home;
        for (int axis = 0; axis < 3; ++axis)
        {
            const double coordinate = std::floor(p[axis] / radius);
            if (!std::isfinite(coordinate) || std::abs(coordinate)
                >= static_cast<double>(std::numeric_limits<long long>::max()))
                throw std::invalid_argument("Invalid TCC particle coordinate");
            home[axis] = static_cast<long long>(coordinate);
        }

        for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y)
        for (int z = -1; z <= 1; ++z)
        {
            const Cell cell = {{home[0] + x, home[1] + y, home[2] + z}};
            const auto found = cells.find(cell);
            if (found == cells.end()) continue;
            for (int j : found->second)
            {
                const Point delta = difference(p, particles[j].point);
                const double squared = dotProduct(delta, delta);
                if (squared < radiusSquared) pairs.push_back({{i, j}});
            }
        }
        cells[home].push_back(i);
    }
}

inline void screenedGraph(const std::vector<Particle>& particles, double cutoffSquared,
                          const std::vector<BondPair>& pairs, CandidateLists& candidates, Graph& graph)
{
    const int n = static_cast<int>(particles.size());
    candidates.resize(n);
    graph.resize(n);
    for (auto& list : candidates) list.clear();
    for (auto& list : graph) list.clear();

    for (const BondPair& pair : pairs)
    {
        const int i = pair[0], j = pair[1];
        const Point delta = difference(particles[i].point, particles[j].point);
        const double squared = dotProduct(delta, delta);
        if (squared < cutoffSquared)
        {
            candidates[i].push_back({squared, j, delta});
            candidates[j].push_back({squared, i, {{-delta[0], -delta[1], -delta[2]}}});
        }
    }

    for (int i = 0; i < n; ++i)
    {
        auto& ordered = candidates[i];
        std::sort(ordered.begin(), ordered.end(), [](const Candidate& a, const Candidate& b)
        {
            return a.squared < b.squared || (a.squared == b.squared && a.index < b.index);
        });

        for (std::size_t j = 0; j < ordered.size(); ++j)
        {
            const Candidate& ij = ordered[j];
            bool retained = true;
            for (std::size_t k = 0; k < j; ++k)
            {
                // A closer candidate can screen ij even if it was screened itself.
                const Candidate& ik = ordered[k];
                const Point jk = difference(particles[ij.index].point, particles[ik.index].point);
                const double denominator = ik.squared + dotProduct(jk, jk);
                const double numerator = dotProduct(ij.delta, ik.delta) - dotProduct(ij.delta, jk);
                if (denominator != 0 && numerator / denominator - 0.82 > 1.e-6)
                {
                    retained = false;
                    break;
                }
            }
            if (retained)
            {
                // Retention at either endpoint admits the undirected bond.
                graph[i].push_back(ij.index);
                graph[ij.index].push_back(i);
            }
        }
    }

    for (auto& neighbors : graph)
    {
        std::sort(neighbors.begin(), neighbors.end());
        neighbors.erase(std::unique(neighbors.begin(), neighbors.end()), neighbors.end());
    }
}

inline bool contains(const Neighbors& sorted, int v)
{
    return std::binary_search(sorted.begin(), sorted.end(), v);
}

inline void addMotif(Motifs& result, const std::vector<Particle>& particles,
                     Kind kind, std::initializer_list<int> members)
{
    Motif key = {kind, {}};
    int i = 0;
    for (int v : members) key.ids[i++] = particles[v].id;
    std::sort(key.ids.begin(), key.ids.begin() + i);
    result.insert(key);
}

struct CappedTriangle
{
    int tip;
    int cap1;
    int cap2;
    bool cappedBy(int vertex) const { return cap1 == vertex || cap2 == vertex; }
};

inline void triangleMotifs(const Graph& graph, const std::vector<Particle>& particles, Motifs& result)
{
    Neighbors common, caps;
    std::vector<CappedTriangle> triangles;
    for (int a = 0; a < static_cast<int>(graph.size()); ++a)
    for (int b : graph[a])
    {
        if (b <= a) continue;
        common.clear();
        std::set_intersection(graph[a].begin(), graph[a].end(), graph[b].begin(), graph[b].end(),
                              std::back_inserter(common));
        triangles.clear();
        for (int c : common)
        {
            caps.clear();
            std::set_intersection(common.begin(), common.end(), graph[c].begin(), graph[c].end(),
                                  std::back_inserter(caps));
            if (caps.size() == 1 && c > b)
                addMotif(result, particles, FOUR_A, {a, b, c, caps[0]});
            if (caps.size() == 2)
            {
                if (c > b) addMotif(result, particles, FIVE_A, {a, b, c, caps[0], caps[1]});
                triangles.push_back({c, caps[0], caps[1]});
            }
        }

        // Pairs of sp3c rings sharing ab give 6Z if their other ring
        // vertices cap one another and their spindle sets are disjoint.
        for (std::size_t i = 0; i < triangles.size(); ++i)
        for (std::size_t j = i + 1; j < triangles.size(); ++j)
        {
            const CappedTriangle& first = triangles[i];
            const CappedTriangle& second = triangles[j];
            if (first.cappedBy(second.tip) && second.cappedBy(first.tip)
                && !first.cappedBy(second.cap1) && !first.cappedBy(second.cap2))
                addMotif(result, particles, SIX_Z,
                         {a, b, first.cap1, first.cap2, second.cap1, second.cap2});
        }
    }
}

inline bool hasThirdSpindle(const Graph& graph, const std::array<int, 5>& ring,
                            int size, int u, int v)
{
    for (int w : graph[ring[0]])
    {
        if (w == u || w == v) continue;
        int k = 1;
        while (k < size && contains(graph[ring[k]], w)) ++k;
        if (k == size) return true;
    }
    return false;
}

// Grow an induced path from its smallest vertex. A bond back to its
// start completes a 4/5 cycle, or a triangle that cannot be extended.
inline void extendRing(const Graph& graph, const std::vector<Particle>& particles, Motifs& result,
                       const Neighbors& common, int u, int v, std::array<int, 5>& ring, int length)
{
    for (int vertex : graph[ring[length - 1]])
    {
        if (vertex <= ring[0] || !contains(common, vertex)
            || std::find(ring.begin() + 1, ring.begin() + length, vertex) != ring.begin() + length)
            continue;

        bool hasChord = false;
        for (int k = 1; k + 1 < length; ++k)
            if (contains(graph[ring[k]], vertex)) { hasChord = true; break; }
        if (hasChord) continue;
        ring[length] = vertex;
        const int size = length + 1;
        if (length >= 2 && contains(graph[ring[0]], vertex))
        {
            if (size < 4 || ring[1] >= vertex || hasThirdSpindle(graph, ring, size, u, v))
                continue;
            if (size == 4) addMotif(result, particles, SIX_A, {ring[0], ring[1], ring[2], ring[3], u, v});
            else addMotif(result, particles, SEVEN_A, {ring[0], ring[1], ring[2], ring[3], ring[4], u, v});
        }
        else if (size < 5 && size < static_cast<int>(common.size()))
            extendRing(graph, particles, result, common, u, v, ring, size);
    }
}

inline void ringMotifs(const Graph& graph, const std::vector<Particle>& particles, Motifs& result)
{
    std::vector<int> sharedCount(graph.size(), 0);
    Neighbors touched, common;
    for (int u = 0; u < static_cast<int>(graph.size()); ++u)
    {
        if (graph[u].size() < 4) continue;
        touched.clear();
        for (int w : graph[u])
        for (int v : graph[w])
        {
            if (v <= u) continue;
            if (sharedCount[v]++ == 0) touched.push_back(v);
        }
        for (int v : touched)
        {
            const int nCommon = sharedCount[v];
            sharedCount[v] = 0;
            if (nCommon < 4) continue;
            common.clear();
            std::set_intersection(graph[u].begin(), graph[u].end(), graph[v].begin(), graph[v].end(),
                                  std::back_inserter(common));
            std::array<int, 5> ring;
            for (int start : common)
            {
                ring[0] = start;
                extendRing(graph, particles, result, common, u, v, ring, 1);
            }
        }
    }
}
inline Motifs classifyGraph(const Graph& graph, const std::vector<Particle>& particles)
{
    Motifs result;
    triangleMotifs(graph, particles, result);
    ringMotifs(graph, particles, result);
    return result;
}
} // namespace detail

// The caller supplies globally unique body IDs and stable snapshot order
// (the latter breaks equal-distance ties in modified Voronoi screening).
inline Motifs classify(const std::vector<Particle>& particles, double absoluteCutoff)
{
    detail::Graph graph;
    detail::CandidateLists candidates;
    std::vector<detail::BondPair> pairs;
    detail::findPairs(particles, absoluteCutoff, pairs);
    detail::screenedGraph(particles, detail::checkedSquaredCutoff(absoluteCutoff), pairs, candidates, graph);
    return detail::classifyGraph(graph, particles);
}

class Detector
{
    double referenceCutoff_ = 0;
    std::vector<Particle> referenceParticles_;
    std::vector<detail::BondPair> pairs_;
    detail::CandidateLists candidates_;
    detail::Graph previousGraph_, graph_;
    Motifs motifs_;
    bool unchanged_ = false;

public:
    bool topologyUnchanged() const { return unchanged_; }

    const Motifs& classify(const std::vector<Particle>& particles, double absoluteCutoff)
    {
        const double squaredCutoff = detail::checkedSquaredCutoff(absoluteCutoff);
        const bool sameIds = referenceCutoff_ > 0 && referenceParticles_.size() == particles.size()
            && std::equal(referenceParticles_.begin(), referenceParticles_.end(), particles.begin(),
                          [](const Particle& a, const Particle& b) { return a.id == b.id; });
        bool rebuild = !sameIds || absoluteCutoff != referenceCutoff_;
        if (!rebuild)
        {
            const double limit = 0.05 * absoluteCutoff;
            for (std::size_t i = 0; i < particles.size(); ++i)
            {
                const Point delta = detail::difference(particles[i].point, referenceParticles_[i].point);
                if (!(detail::dotProduct(delta, delta) <= limit * limit))
                {
                    rebuild = true;
                    break;
                }
            }
        }
        if (rebuild)
        {
            // An omitted pair starts at >=1.125r and can approach by at
            // most 2*0.05r before a rebuild. It cannot enter the strict r cutoff.
            detail::findPairs(particles, 1.125 * absoluteCutoff, pairs_);
            referenceParticles_ = particles;
            referenceCutoff_ = absoluteCutoff;
        }
        detail::screenedGraph(particles, squaredCutoff, pairs_, candidates_, graph_);
        unchanged_ = sameIds && graph_ == previousGraph_;
        if (!unchanged_)
        {
            motifs_ = detail::classifyGraph(graph_, particles);
            previousGraph_.swap(graph_);
        }
        return motifs_;
    }
};

// External normal and tangential contact loads on one motif.
class CompressionFrame
{
    struct PairForce
    {
        BodyId partner;
        Point force; // Normal plus tangential force on this endpoint.
    };

    struct Grain
    {
        Point position;
        Point wall;
        std::vector<PairForce> pairs;
    };

    std::unordered_map<BodyId, Grain> grains_;

public:
    explicit CompressionFrame(const std::vector<Particle>& particles)
    {
        grains_.reserve(particles.size());
        for (const Particle& p : particles)
        {
            if (!grains_.emplace(p.id, Grain{p.point, {}, {}}).second)
                throw std::invalid_argument("Duplicate grain ID in TCC compression frame");
        }
    }

    void addWall(BodyId id, const Point& forceOnGrain)
    {
        Point& wall = grains_.at(id).wall;
        for (int j = 0; j < 3; ++j) wall[j] += forceOnGrain[j];
    }

    // Supply each interparticle contact once, with the solver's first-endpoint
    // sign. Keep individual contacts so internal forces can be omitted even
    // when they are much larger than external loads on the same grain.
    void addPair(BodyId first, BodyId second, const Point& forceOnFirst)
    {
        if (first == second) throw std::invalid_argument("TCC contact endpoints coincide");
        Grain& a = grains_.at(first);
        Grain& b = grains_.at(second);
        a.pairs.push_back({second, forceOnFirst});
        b.pairs.push_back({first, {{-forceOnFirst[0], -forceOnFirst[1], -forceOnFirst[2]}}});
    }

    bool centroidInBox(const Motif& motif, const Point& low, const Point& high) const
    {
        Point sum = {};
        const int n = memberCount(motif.kind);
        for (int i = 0; i < n; ++i)
        {
            const auto grain = grains_.find(motif.ids[i]);
            if (grain == grains_.end()) return false;
            for (int d = 0; d < 3; ++d) sum[d] += grain->second.position[d];
        }
        for (int d = 0; d < 3; ++d)
        {
            const double coordinate = sum[d]/n;
            if (!(coordinate >= low[d] - 1e-12 && coordinate <= high[d] + 1e-12))
                return false;
        }
        return true;
    }

    double compression(const Motif& motif) const
    {
        const int count = memberCount(motif.kind);
        std::array<const Grain*, 7> members;
        Point centroid = {};
        for (int i = 0; i < count; ++i)
        {
            members[i] = &grains_.at(motif.ids[i]);
            for (int j = 0; j < 3; ++j) centroid[j] += members[i]->position[j];
        }
        for (double& component : centroid) component /= count;

        double virial = 0, sumSquared = 0;
        for (int i = 0; i < count; ++i)
        {
            const Grain& grain = *members[i];
            const Point r = detail::difference(grain.position, centroid);
            Point external = grain.wall;
            for (const PairForce& contact : grain.pairs)
            {
                if (std::binary_search(motif.ids.begin(), motif.ids.begin() + count, contact.partner))
                    continue;
                for (int j = 0; j < 3; ++j) external[j] += contact.force[j];
            }
            virial += detail::dotProduct(r, external);
            sumSquared += detail::dotProduct(r, r);
        }
        const double radiusOfGyration = std::sqrt(sumSquared / count);
        if (!(radiusOfGyration > 0)) return std::numeric_limits<double>::quiet_NaN();
        return -1000.0 * virial / (count * radiusOfGyration);
    }
};

// Every positive DEM interval contributes all pore motifs present at its start.
// The two extra bins on each axis represent missing data and the upper tail.
class PoreRisk
{
    struct Cell
    {
        std::uint64_t steps = 0, breakups = 0, exits = 0;
        double seconds = 0;
    };

    std::vector<double> cm_, age_, bounds_;
    std::vector<Cell> cells_;

    static void checkEdges(const std::vector<double>& values, bool ages)
    {
        for (std::size_t i = 0; i < values.size(); ++i)
            if (!std::isfinite(values[i]) || (i && values[i] <= values[i-1])
                || (ages && values[i] <= 0))
                throw std::runtime_error("Invalid TCC pore risk bin edges");
    }

    static void writeNumbers(std::ostream& out, const std::vector<double>& v)
    {
        for (double a : v) out << a << ' ';
        out << '\n';
    }

    static void matchNumbers(std::istream& in, const std::vector<double>& expected)
    {
        for (double value : expected)
        {
            double actual;
            if (!(in >> actual) || actual != value)
                throw std::runtime_error("TCC pore risk config differs from its checkpoint");
        }
    }

    static void writeLimits(std::ostream& out, const std::vector<double>& edges, int bin, bool age)
    {
        out << bin << ',';
        if (bin > 0) out << edges[bin-1];
        else if (age && bin == 0) out << 0;
        out << ',';
        if (bin >= 0 && static_cast<std::size_t>(bin) < edges.size()) out << edges[bin];
    }

public:
    PoreRisk() { configure({0,0.01,0.1,1},{0.001,0.01,0.1,1},{}); }

    void configure(const std::vector<double>& cm, const std::vector<double>& age,
                   const std::vector<double>& bounds)
    {
        checkEdges(cm, false);
        checkEdges(age, true);
        if (!bounds.empty() && bounds.size() != 6) throw std::runtime_error("Invalid TCC pore risk box");
        for (std::size_t i = 0; i < bounds.size(); i += 2)
            if (!std::isfinite(bounds[i]) || !std::isfinite(bounds[i+1]) || bounds[i] > bounds[i+1])
                throw std::runtime_error("Invalid TCC pore risk box bounds");
        const std::size_t maxInt = static_cast<std::size_t>(std::numeric_limits<int>::max());
        if ((age.size()+2) > maxInt/KIND_COUNT/(cm.size()+2))
            throw std::runtime_error("Too many TCC pore risk bins");
        cm_ = cm; age_ = age; bounds_ = bounds;
        cells_.assign(KIND_COUNT*(age_.size()+2)*(cm_.size()+2), Cell());
    }

    PoreRisk emptyCopy() const
    {
        PoreRisk fresh;
        fresh.configure(cm_,age_,bounds_);
        return fresh;
    }

    int cell(Kind kind, bool knownAge, double age, bool hasCm, double cm) const
    {
        const int a = knownAge ? 1 + int(std::upper_bound(age_.begin(),age_.end(),age)-age_.begin()) : 0;
        const int c = hasCm ? 1 + int(std::upper_bound(cm_.begin(),cm_.end(),cm)-cm_.begin()) : 0;
        return int((kind*(age_.size()+2)+a)*(cm_.size()+2)+c);
    }

    void expose(int i, double seconds)
    {
        Cell& cell = cells_[i];
        ++cell.steps;
        cell.seconds += seconds;
    }

    void terminate(int i, bool exit)
    {
        Cell& cell = cells_[i];
        if (exit) ++cell.exits;
        else ++cell.breakups;
    }

    bool validPriorCell(int i, Kind k) const
    {
        if (i == -1) return true;
        const std::size_t stride = (age_.size()+2)*(cm_.size()+2);
        return i >= 0 && std::size_t(i)/stride == std::size_t(k);
    }

    void csv(std::ostream& out) const
    {
        out << std::setprecision(17)
            << "motif,age_bin,age_lower_s,age_upper_s,CM_bin,CM_lower_mN_per_grain,"
            << "CM_upper_mN_per_grain,at_risk_steps,at_risk_s,breakups,exits,breakup_rate_per_s\n";
        for (std::size_t i = 0; i < cells_.size(); ++i)
        {
            const Cell& cell = cells_[i];
            if (!cell.steps) continue;
            const std::size_t r = i/(cm_.size()+2);
            out << name(static_cast<Kind>(r/(age_.size()+2))) << ',';
            writeLimits(out,age_,int(r%(age_.size()+2))-1,true);
            out << ',';
            writeLimits(out,cm_,int(i%(cm_.size()+2))-1,false);
            out << ',' << cell.steps << ',' << cell.seconds << ',' << cell.breakups
                << ',' << cell.exits << ',';
            if (cell.seconds > 0) out << cell.breakups/cell.seconds;
            out << '\n';
        }
    }

    void save(std::ostream& out, bool enabled) const
    {
        std::size_t n = 0;
        for (const auto& cell : cells_) if (cell.steps) ++n;
        out << "RISK " << cm_.size() << ' ' << age_.size() << ' ' << bounds_.size()
            << ' ' << n << ' ' << enabled << '\n';
        writeNumbers(out,cm_); writeNumbers(out,age_); writeNumbers(out,bounds_);
        for (std::size_t i = 0; i < cells_.size(); ++i)
        {
            const Cell& c = cells_[i];
            if (c.steps) out << i << ' ' << c.steps << ' ' << c.seconds << ' '
                             << c.breakups << ' ' << c.exits << '\n';
        }
    }

    void load(std::istream& in, bool enabled)
    {
        std::string tag;
        std::size_t nc=0, na=0, nb=0, used=0;
        bool savedEnabled;
        if (!(in >> tag >> nc >> na >> nb >> used >> savedEnabled) || savedEnabled != enabled
            || tag!="RISK" || nc!=cm_.size()
            || na!=age_.size() || nb!=bounds_.size() || used>cells_.size())
            throw std::runtime_error("Incompatible TCC pore risk checkpoint configuration");
        matchNumbers(in,cm_); matchNumbers(in,age_); matchNumbers(in,bounds_);
        for (std::size_t row = 0; row < used; ++row)
        {
            std::size_t i;
            Cell c;
            if (!(in >> i >> c.steps >> c.seconds >> c.breakups >> c.exits)
                || i >= cells_.size() || cells_[i].steps || !c.steps || !(c.seconds > 0)
                || !std::isfinite(c.seconds) || c.exits>c.steps || c.breakups>c.steps-c.exits)
                throw std::runtime_error("Invalid TCC pore risk checkpoint cell");
            cells_[i] = c;
        }
    }
};

// Track continuous episodes between DEM substeps and integrate their compression.
struct LifetimeEvent
{
    Motif motif;
    double birth, death, lifetime, covered, integral; // seconds; integral in (mN/grain)*s
    bool fullCoverage;
    bool exited;
};

class Lifetime
{
public:
    // Return false when no force sample is available. A measured zero is valid.
    typedef std::function<bool(const Motif&, double&)> ReadCm;
    typedef std::function<void(const LifetimeEvent&)> Emit;
    typedef std::function<bool(const Motif&)> InPore;

private:
    struct Episode
    {
        double birth;
        bool knownBirth;
        double covered = 0;
        double integral = 0;
        double lastCm = 0;
        bool hasCm = false;
        bool fullCoverage = true;
        bool inPore = false;
        // Start bin of the last positive interval, for an endpoint roster
        // change at the same physical time (including immediately on restart).
        int previousRiskCell = -1;

        Episode(double t, bool known) : birth(t), knownBirth(known) {}
    };

    std::map<Motif, Episode> active_;
    bool sampled_ = false;
    double lastTime_ = 0;        // Monotonic physical time written to the raw log.
    double solverAnchor_ = 0;    // A resumed OpenFOAM clock can start at a rounded label.
    double physicalAnchor_ = 0;
    BodyId maxBodyId_ = -1;
    std::uint64_t restoredOffset_ = 0, restoredExitOffset_ = 0;
    PoreRisk risk_;
    bool riskEnabled_ = false;
    double hazardStart_ = 0;
    bool needsPoreSeed_ = false;

    static void require(bool valid, const std::string& message)
    {
        if (!valid) throw std::runtime_error("TCC lifetime: " + message);
    }

    static bool sameTime(double a, double b)
    {
        return std::isfinite(a) && std::isfinite(b)
            && std::abs(a-b) <= 128*std::numeric_limits<double>::epsilon()
            *std::max(1.0, std::max(std::abs(a), std::abs(b)));
    }

    double physicalTime(double solverTime) const
    {
        return solverAnchor_ == physicalAnchor_ ? solverTime
            : physicalAnchor_ + (solverTime - solverAnchor_);
    }

    double observationTime(double solverTime) const
    {
        const double time = physicalTime(solverTime);
        require(std::isfinite(time) && (!sampled_ || time >= lastTime_),
                "non-finite or decreasing observation time");
        return time;
    }

    // Assign every interval to its state at the left endpoint, including the
    // final interval before death/exit and intervals of still-active motifs.
    void recordExposure(const Motif& key, Episode& e, double dt)
    {
        if (dt <= 0) return;
        e.previousRiskCell = e.inPore
            ? risk_.cell(key.kind, e.knownBirth, lastTime_-e.birth, e.hasCm, e.lastCm)
            : -1;
        if (e.previousRiskCell >= 0) risk_.expose(e.previousRiskCell, dt);
    }

    void updateLive(const Motif& key, Episode& e, double dt, const ReadCm& read,
                    const InPore& inPore)
    {
        recordExposure(key, e, dt);
        e.inPore = riskEnabled_ && inPore && inPore(key);
        double value = 0;
        const bool measured = read && read(key, value) && std::isfinite(value);
        if (dt > 0 && e.knownBirth)
        {
            if (e.hasCm && measured)
            {
                e.integral += dt*(0.5*e.lastCm + 0.5*value);
                e.covered += dt;
            }
            else e.fullCoverage = false;
        }
        // A same-time roster check can lack a fresh force solution. Retain the
        // valid sample just taken at this instant for surviving motifs.
        if (measured || dt > 0)
        {
            e.hasCm = measured;
            e.lastCm = measured ? value : 0;
        }
    }

    void finish(const Motif& key, Episode& e, double time,
                const std::set<BodyId>& present, const Emit& emit)
    {
        bool exited = false;
        for (int i = 0; i < memberCount(key.kind); ++i)
            if (!present.count(key.ids[i])) { exited = true; break; }
        recordExposure(key, e, time-lastTime_);
        if (e.previousRiskCell >= 0) risk_.terminate(e.previousRiskCell, exited);
        if (!e.knownBirth) return; // Its exact lifetime cannot enter a survival curve.

        // The motif is absent at time, so hold its last live sample only over
        // this final observation interval. An unavailable sample stays missing.
        const double dt = time - lastTime_;
        const double age = time - e.birth;
        const bool full = age > 0 && e.fullCoverage && (dt == 0 || e.hasCm);
        const double covered = full ? age : std::min(age, e.covered + (e.hasCm ? dt : 0));
        const double integral = e.integral + (e.hasCm ? dt*e.lastCm : 0);
        require(std::isfinite(integral), "compression integral overflow");
        emit(LifetimeEvent{key, e.birth, time, age, covered, integral, full, exited});
    }

public:
    double referenceDiameter = 0;
    BodyId maxBodyId() const { return maxBodyId_; }
    void updateMaxBodyId(BodyId id) { maxBodyId_ = std::max(maxBodyId_, id); }
    std::uint64_t restoredOffset() const { return restoredOffset_; }
    std::uint64_t restoredExitOffset() const { return restoredExitOffset_; }

    void configurePoreRisk(const std::vector<double>& cm, const std::vector<double>& age,
                           const std::vector<double>& bounds = {})
    {
        require(!sampled_, "pore risk settings cannot change within a run");
        risk_.configure(cm, age, bounds);
        riskEnabled_ = true;
    }

    bool needsPoreSeed() const { return needsPoreSeed_; }
    void seedPoreLocation(const InPore& inPore)
    {
        if (!needsPoreSeed_) return;
        for (auto& item : active_)
            item.second.inPore = riskEnabled_ && inPore && inPore(item.first);
        needsPoreSeed_ = false;
    }

    // A preserved bond graph still needs a fresh force sample for every motif.
    void advanceUnchanged(double solverTime, const ReadCm& read, const InPore& inPore = {})
    {
        const double time = observationTime(solverTime);
        require(sampled_, "missing first observation");
        for (auto& item : active_)
            updateLive(item.first, item.second, time-lastTime_, read, inPore);
        lastTime_ = time;
    }

    void observe(double solverTime, const Motifs& motifs, const std::set<BodyId>& present,
                 const ReadCm& read, const Emit& emit, bool knownBirths = true, const InPore& inPore = {})
    {
        const double time = observationTime(solverTime);
        if (!sampled_) hazardStart_ = time;
        if (!present.empty()) updateMaxBodyId(*present.rbegin());
        const double dt = sampled_ ? time-lastTime_ : 0;
        // Linear merge of sorted keys avoids reallocating persistent episodes.
        auto old = active_.begin();
        auto now = motifs.begin();
        while (old != active_.end() || now != motifs.end())
        {
            if (now == motifs.end() || (old != active_.end() && old->first < *now))
            {
                finish(old->first, old->second, time, present, emit);
                old = active_.erase(old);
            }
            else if (old == active_.end() || *now < old->first)
            {
                auto fresh = active_.emplace_hint(old, *now, Episode(time, knownBirths));
                updateLive(fresh->first, fresh->second, 0, read, inPore);
                ++now;
            }
            else
            {
                updateLive(old->first, old->second, dt, read, inPore);
                ++old;
                ++now;
            }
        }
        sampled_ = true;
        lastTime_ = time;
    }

    // The caller flushes the raw event log before handing us its byte offset.
    void dump(double solverTime, const std::string& directory, std::uint64_t bytes,
              std::uint64_t exitBytes) const
    {
        require(sampled_ && sameTime(physicalTime(solverTime), lastTime_),
                "no matching observation for checkpoint");
        const std::string path = directory + "/checkpoint.dat";
        const std::string temporary = path + ".tmp";
        std::ofstream out(temporary.c_str(), std::ios::trunc);
        require(out.good(), "cannot create " + temporary);
        out << std::setprecision(17) << "TCC_EVENTS 3\n" << solverTime << ' ' << lastTime_
            << ' ' << referenceDiameter << ' ' << maxBodyId_ << ' ' << bytes
            << ' ' << active_.size() << ' ' << exitBytes << ' ' << hazardStart_ << '\n';
        for (const auto& item : active_)
        {
            const Motif& key = item.first;
            const Episode& e = item.second;
            out << static_cast<int>(key.kind);
            for (int i = 0; i < memberCount(key.kind); ++i) out << ' ' << key.ids[i];
            out << ' ' << e.birth << ' ' << e.knownBirth << ' ' << e.covered << ' '
                << e.integral << ' ' << e.hasCm << ' ' << e.lastCm << ' ' << e.fullCoverage
                << ' ' << e.inPore << ' ' << e.previousRiskCell << '\n';
        }
        risk_.save(out, riskEnabled_);
        out << "END\n";
        out.close();
        require(out.good(), "cannot write " + temporary);
        if (riskEnabled_)
        {
            const std::string csvPath = directory + "/poreRisk.csv";
            const std::string csvTemp = csvPath + ".tmp";
            std::ofstream csv(csvTemp.c_str(), std::ios::trunc);
            risk_.csv(csv);
            csv.close();
            require(csv.good(), "cannot write " + csvTemp);
            require(std::rename(csvTemp.c_str(), csvPath.c_str()) == 0, "cannot replace " + csvPath);
        }
        require(std::rename(temporary.c_str(), path.c_str()) == 0, "cannot replace " + path);
    }

    bool restore(const std::string& directory, double expectedTime,
                 const std::function<bool(double)>& sameDirectory = {})
    {
        const std::string path = directory + "/checkpoint.dat";
        struct stat fileInfo;
        if (::stat(path.c_str(), &fileInfo) != 0)
        {
            require(errno == ENOENT, "cannot inspect " + path);
            return false; // Original solver snapshot, with no lifetime state.
        }

        std::ifstream in(path.c_str());
        Lifetime saved;
        saved.risk_ = risk_.emptyCopy();
        saved.riskEnabled_ = riskEnabled_;
        std::string tag;
        int version = 0;
        double stamp = 0;
        std::size_t count = 0;
        in >> tag >> version >> stamp >> saved.lastTime_ >> saved.referenceDiameter >> saved.maxBodyId_
           >> saved.restoredOffset_ >> count;
        require(in.good() && tag == "TCC_EVENTS" && (version == 2 || version == 3) && std::isfinite(stamp)
                && std::isfinite(saved.lastTime_)
                && std::isfinite(expectedTime)
                && (sameTime(stamp, expectedTime) || (sameDirectory && sameDirectory(stamp)))
                && std::isfinite(saved.referenceDiameter) && saved.referenceDiameter >= 0
                && saved.maxBodyId_ >= -1, "invalid header or timestamp in " + path);

        if (version == 3)
        {
            in >> saved.restoredExitOffset_ >> saved.hazardStart_;
            require(in.good() && std::isfinite(saved.hazardStart_) && saved.hazardStart_<=saved.lastTime_,
                    "invalid pore risk tracking origin");
        }
        else
        {
            // Version 2 recorded lifetimes but neither past pore exposure nor
            // discharged episodes. Coverage begins at the recovered clock.
            saved.hazardStart_ = saved.lastTime_;
            saved.needsPoreSeed_ = true;
        }

        for (std::size_t j = 0; j < count; ++j)
        {
            int kind = -1;
            in >> kind;
            require(in.good() && kind >= 0 && kind < KIND_COUNT, "invalid motif type in " + path);
            Motif key = {};
            key.kind = static_cast<Kind>(kind);
            for (int i = 0; i < memberCount(key.kind); ++i)
            {
                in >> key.ids[i];
                require(in.good() && key.ids[i] >= 0 && key.ids[i] <= saved.maxBodyId_
                        && (!i || key.ids[i] > key.ids[i-1]), "invalid member IDs in " + path);
            }
            Episode e(0, false);
            in >> e.birth >> e.knownBirth >> e.covered >> e.integral >> e.hasCm >> e.lastCm
               >> e.fullCoverage;
            if (version == 3) in >> e.inPore >> e.previousRiskCell;
            require(in.good() && saved.risk_.validPriorCell(e.previousRiskCell,key.kind) && std::isfinite(e.birth) && e.birth <= saved.lastTime_ && e.covered >= 0
                    && std::isfinite(e.covered) && std::isfinite(e.integral) && std::isfinite(e.lastCm),
                    "invalid episode in " + path);
            require(saved.active_.emplace(key, e).second, "duplicate active motif in " + path);
        }
        if (version == 3) saved.risk_.load(in, saved.riskEnabled_);
        in >> tag;
        require(!in.fail() && tag == "END" && (in >> std::ws).eof(),
                "truncated or trailing checkpoint data in " + path);
        saved.sampled_ = true;
        saved.solverAnchor_ = expectedTime;
        saved.physicalAnchor_ = saved.lastTime_;
        *this = std::move(saved);
        return true;
    }
};

// One CSV row per completed in-domain breakup, written on the master rank.
class EventLog
{
    std::ofstream out_;
    std::string path_;
    bool dirty_ = false;
    bool exitLog_;

    const std::string& header() const
    {
        static const std::string h =
            "motif,member_ids,birth_s,death_s,lifetime_s,CM_mean_mN_per_grain,"
            "CM_coverage_s,CM_integral_mN_s_per_grain,CM_observed_mean_mN_per_grain\n";
        static const std::string exits = "motif,member_ids,birth_s,exit_s,lifetime_s\n";
        return exitLog_ ? exits : h;
    }

    static bool fileSize(const std::string& path, std::uint64_t& size)
    {
        struct stat info;
        if (::stat(path.c_str(), &info) == 0)
        {
            if (!S_ISREG(info.st_mode))
                throw std::runtime_error("Expected a regular TCC event file at " + path);
            size = static_cast<std::uint64_t>(info.st_size);
            return true;
        }
        if (errno == ENOENT) return false;
        throw std::runtime_error("Cannot inspect " + path + ": " + std::strerror(errno));
    }

    void readHeader(std::istream& in, const std::string& path) const
    {
        std::string line;
        if (!std::getline(in, line) || in.eof() || line + '\n' != header())
            throw std::runtime_error("Missing or incompatible TCC event header in " + path);
    }

    void openOutput(const std::string& path, std::ios_base::openmode mode)
    {
        if (out_.is_open()) throw std::logic_error("TCC event file is already open");
        path_ = path;
        out_.imbue(std::locale::classic());
        out_.open(path.c_str(), std::ios::out | std::ios::binary | mode);
        if (!out_) throw std::runtime_error("Cannot open TCC event file " + path);
        out_ << std::setprecision(std::numeric_limits<double>::max_digits10);
    }

    void appendAt(const std::string& path, std::uint64_t saved, std::uint64_t actual)
    {
        if (actual > saved && ::truncate(path.c_str(), static_cast<off_t>(saved)) != 0)
            throw std::runtime_error("Cannot remove the superseded TCC event tail in "
                                     + path + ": " + std::strerror(errno));
        openOutput(path, std::ios::app);
    }

public:
    explicit EventLog(bool exits = false) : exitLog_(exits) {}

    void openNew(const std::string& path)
    {
        openOutput(path, std::ios::trunc);
        out_ << header();
        dirty_ = true;
        flush();
    }

    // The byte offset, stored alongside particle restart data, distinguishes
    // events on opposite sides of a write even if their timestamps coincide.
    void resume(const std::string& path, std::uint64_t saved)
    {
        std::uint64_t actual = 0;
        if (!fileSize(path, actual))
        {
            if (saved == header().size()) { openNew(path); return; }
            throw std::runtime_error("Restore the TCC event file matching the checkpoint: " + path);
        }
        if (saved < header().size() || saved > actual)
            throw std::runtime_error("TCC event file is shorter than its checkpoint or has an invalid offset: " + path);
        {
            std::ifstream in(path.c_str(), std::ios::binary);
            readHeader(in, path);
            in.seekg(static_cast<std::streamoff>(saved - 1));
            if (in.get() != '\n')
                throw std::runtime_error("TCC checkpoint offset is not a row boundary in " + path);
        }
        appendAt(path, saved, actual);
    }

    // Older solver snapshots carry no event offset. Retain complete rows up
    // to the restart time if the case already has a chronological event file.
    void resumeLegacy(const std::string& path, double time)
    {
        std::uint64_t actual = 0;
        if (!fileSize(path, actual)) { openNew(path); return; }
        std::uint64_t keep = header().size();
        {
            std::ifstream in(path.c_str(), std::ios::binary);
            readHeader(in, path);
            std::string line;
            double previous = -std::numeric_limits<double>::infinity();
            while (std::getline(in, line))
            {
                if (in.eof()) break;  // interrupted trailing row
                std::istringstream row(line);
                row.imbue(std::locale::classic());
                std::string field;
                for (int k = 0; k < 3; ++k)
                    if (!std::getline(row, field, ',')) break;
                double death;
                if (!(row >> death) || row.get() != ',' || !std::isfinite(death) || death < previous)
                    throw std::runtime_error("Invalid TCC event or nonchronological death time in " + path);
                if (death > time) break;
                previous = death;
                keep = static_cast<std::uint64_t>(in.tellg());
            }
            if (in.bad()) throw std::runtime_error("Failed to read TCC events in " + path);
        }
        appendAt(path, keep, actual);
    }

    void append(const LifetimeEvent& e)
    {
        if (e.exited != exitLog_) throw std::logic_error("Wrong TCC event destination");
        out_ << name(e.motif.kind) << ',';
        for (int i = 0; i < memberCount(e.motif.kind); ++i)
        {
            if (i) out_ << ' ';
            out_ << e.motif.ids[i];
        }
        out_ << ',' << e.birth << ',' << e.death << ',' << e.lifetime;
        if (!exitLog_)
        {
            out_ << ',';
            if (e.fullCoverage && e.lifetime > 0) out_ << e.integral/e.lifetime;
            out_ << ',' << e.covered << ',';
            if (e.covered > 0) out_ << e.integral;
            out_ << ',';
            if (e.covered > 0) out_ << e.integral/e.covered;
        }
        out_ << '\n';
        if (!out_) throw std::runtime_error("Failed to append to " + path_);
        dirty_ = true;
    }

    void flush()
    {
        if (!dirty_) return;
        out_.flush();
        if (!out_) throw std::runtime_error("Failed to flush " + path_);
        dirty_ = false;
    }

    std::uint64_t snapshotOffset()
    {
        flush();
        const std::streamoff offset = out_.tellp();
        if (offset < 0) throw std::runtime_error("Failed to locate last event row in " + path_);
        return static_cast<std::uint64_t>(offset);
    }
};

} // namespace standardTcc

struct Foam::openHFDIBDEM::TccAnalysis
{
    standardTcc::Detector detector;
    standardTcc::Lifetime lifetime;
    standardTcc::EventLog events;
    standardTcc::EventLog exits{true};
    bool poreRisk = false;
    standardTcc::Point poreMin{}, poreMax{};
};

using namespace Foam;
using namespace contactModel;

namespace
{

label dominantWallDirection(const vector& normal)
{
    const scalar ax = mag(normal[0]);
    const scalar ay = mag(normal[1]);
    const scalar az = mag(normal[2]);

    if (ax >= ay && ax >= az)
    {
        return 0;
    }
    else if (ay >= ax && ay >= az)
    {
        return 1;
    }

    return 2;
}

label axisAlignedWallDirection(const vector& normal)
{
    if (mag(normal) <= VSMALL)
    {
        return -1;
    }

    const vector normalHat(normal/mag(normal));
    label normalDirection = -1;
    label nonZeroDirections = 0;

    for (label dir = 0; dir < 3; dir++)
    {
        if (mag(normalHat[dir]) > 1e-8)
        {
            normalDirection = dir;
            nonZeroDirections++;
        }
    }

    return nonZeroDirections == 1 ? normalDirection : -1;
}

}

//---------------------------------------------------------------------------//
openHFDIBDEM::openHFDIBDEM(const Foam::fvMesh& mesh)
:
mesh_(mesh),
HFDIBDEMDict_
(
    IOobject
    (
        "HFDIBDEMDict",
        "constant",
        mesh_,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
),
transportProperties_
(
    IOobject
    (
        "transportProperties",
        "constant",
        mesh_,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
),
bodyNames_(HFDIBDEMDict_.lookup("bodyNames")),
prtcInfoTable_(0),
stepDEM_(readScalar(HFDIBDEMDict_.lookup("stepDEM"))),
recordSimulation_(readBool(HFDIBDEMDict_.lookup("recordSimulation")))
{
    if (HFDIBDEMDict_.found("recordTccLifetimes"))
    {
        recordTccLifetimes_ = readBool(HFDIBDEMDict_.lookup("recordTccLifetimes"));
    }
    if (recordTccLifetimes_)
    {
        tccAnalysis_.reset(new TccAnalysis);
    }

    if (recordTccLifetimes_ && HFDIBDEMDict_.found("tccReferenceRegion"))
    {
        const dictionary& region = HFDIBDEMDict_.subDict("tccReferenceRegion");
        tccReferenceMin_ = region.lookup("minBound");
        tccReferenceMax_ = region.lookup("maxBound");
        for (int d = 0; d < 3; ++d)
        {
            if (!std::isfinite(tccReferenceMin_[d]) || !std::isfinite(tccReferenceMax_[d])
                || tccReferenceMin_[d] > tccReferenceMax_[d])
            {
                FatalIOErrorInFunction(region) << "Invalid tccReferenceRegion bounds"
                    << exit(FatalIOError);
            }
        }
        tccReferenceBounded_ = true;
    }

    if (recordTccLifetimes_ && HFDIBDEMDict_.found("tccPoreRisk"))
    {
        const dictionary& risk = HFDIBDEMDict_.subDict("tccPoreRisk");
        const vector low(risk.lookup("minBound"));
        const vector high(risk.lookup("maxBound"));
        const scalarList cmEdges(risk.lookup("cmEdges"));
        const scalarList ageEdges(risk.lookup("ageEdges"));
        std::vector<double> bounds;
        for (int d = 0; d < 3; ++d)
        {
            if (!std::isfinite(low[d]) || !std::isfinite(high[d]) || low[d] >= high[d])
            {
                FatalIOErrorInFunction(risk) << "Invalid tccPoreRisk bounds" << exit(FatalIOError);
            }
            tccAnalysis_->poreMin[d] = low[d];
            tccAnalysis_->poreMax[d] = high[d];
            bounds.push_back(low[d]);
            bounds.push_back(high[d]);
        }
        try
        {
            tccAnalysis_->lifetime.configurePoreRisk
            (
                std::vector<double>(cmEdges.begin(), cmEdges.end()),
                std::vector<double>(ageEdges.begin(), ageEdges.end()), bounds
            );
            tccAnalysis_->poreRisk = true;
        }
        catch (const std::exception& e)
        {
            FatalIOErrorInFunction(risk) << e.what() << exit(FatalIOError);
        }
    }

    wallMotionInfo::clear();

    materialProperties::matProps_insert(
        "None",
        materialInfo("None", 1, 1, 1, 1, 1)
    );

    if(HFDIBDEMDict_.found("recordFirstTimeStep"))
    {
        recordFirstTimeStep_ = readBool(HFDIBDEMDict_.lookup("recordFirstTimeStep"));
    }

    if(HFDIBDEMDict_.found("nSolidsInDomain"))
    {
        solverInfo::setNSolidsTreshnold(readLabel(HFDIBDEMDict_.lookup("nSolidsInDomain")));
    }

    if(HFDIBDEMDict_.found("weightDragByLambda"))
    {
        solverInfo::setDragOverLambdaCeil(readBool(HFDIBDEMDict_.lookup("weightDragByLambda")));
        if(solverInfo::getDragWeightByLambda())
        {
            Info << " -- Drag force is integrated over the immersedbody cells and weighted by solid volume fraction"  << endl;
        }
        else
        {
            Info << " -- Drag force is integrated over the immersedbody cells intergration is over the whole cells" << endl;
        }
    }
    else
    {
        Info << " -- Switch not found, assuming intergration over the immersedbody cells and weighted by solid volume fraction" << endl;
    }


    dictionary demDic = HFDIBDEMDict_.subDict("DEM");
    dictionary materialsDic = demDic.subDict("materials");
    List<word> materialsNames = materialsDic.toc();
    if(demDic.found("increasedDamping"))
    {
        contactModelInfo::setIncreasedDamping(readBool(demDic.lookup("increasedDamping")));
    }
    else
    {
        contactModelInfo::setIncreasedDamping(false);
    }

    forAll(materialsNames, matI)
    {
        dictionary matIDic = materialsDic.subDict(materialsNames[matI]);
        scalar eps = readScalar(matIDic.lookup("eps"));
        if(!contactModelInfo::getIncreasedDamping())
        {
            eps = 0.906463027*eps + 0.093538298;//LinearRegression based on LIGGGHTS data testing
            eps = min(eps, 1.0);
        }

        materialProperties::matProps_insert(
            materialsNames[matI],
            materialInfo(
                materialsNames[matI],
                readScalar(matIDic.lookup("Y")),
                readScalar(matIDic.lookup("nu")),
                readScalar(matIDic.lookup("mu")),
                readScalar(matIDic.lookup("adhN")),
                // readScalar(matIDic.lookup("eps"))
                eps
            )
        );
    }

    if(demDic.found("interfaceAdh"))
    {
        dictionary interfAdhDic = demDic.subDict("interfaceAdh");
        List<word> interNames = interfAdhDic.toc();
        forAll(interNames, interI)
        {
            dictionary interDicI = interfAdhDic.subDict(interNames[interI]);
            wordList interMat = interDicI.lookup("materials");
            string interKey;
            if(interMat[0] < interMat[1])
            {
                interKey += interMat[0];
                interKey += "-";
                interKey += interMat[1];
            }
            else
            {
                interKey += interMat[1];
                interKey += "-";
                interKey += interMat[0];
            }

            interAdhesion::interAdhesion_insert(
                interKey,
                readScalar(interDicI.lookup("value"))
            );
        }
    }

    if(demDic.found("LcCoeff"))
    {
        contactModelInfo::setLcCoeff(readScalar(demDic.lookup("LcCoeff")));
    }
    else
    {
        contactModelInfo::setLcCoeff(4.0);
    }

    if(demDic.found("rotationModel"))
    {
        word rotModel = demDic.lookup("rotationModel");
        if(rotModel == "chen2012")
        {
            contactModelInfo::setRotationModel(0);
        }
        else if(rotModel == "mindlin1953")
        {
            contactModelInfo::setRotationModel(1);
        }
        else
        {
            Info << "Rotation Model not recognized, setting to default mindlin1953" << endl;
            contactModelInfo::setRotationModel(1);
        }    
    }
    else
    {
        Info << "Rotation Model not recognized, setting to default mindlin1953" << endl;
        contactModelInfo::setRotationModel(1);
    }
    

    Info <<" -- Coefficient for characteristic Lenght Lc is set to : "<< contactModelInfo::getLcCoeff() << endl;

    dictionary patchDic = demDic.subDict("collisionPatches");
    List<word> patchNames = patchDic.toc();

    forAll(patchNames, patchI)
    {
        dictionary patchIDic = patchDic.subDict(patchNames[patchI]);

        word patchMaterial = patchIDic.lookup("material");
        vector patchNVec = patchIDic.lookup("nVec");
        vector planePoint = patchIDic.lookup("planePoint");

        bool finitePatch = false;
        vector minBound = vector::zero;
        vector maxBound = vector::zero;

        if (patchIDic.found("finitePatch"))
        {
           finitePatch = readBool(patchIDic.lookup("finitePatch"));
        }

        if (finitePatch && patchIDic.found("vertices"))
        {
            pointField patchVertices(patchIDic.lookup("vertices"));

            if (patchVertices.size() < 3)
            {
                FatalIOErrorInFunction(HFDIBDEMDict_)
                    << "finite collisionPatch " << patchNames[patchI]
                    << " needs at least three ordered vertices."
                    << exit(FatalIOError);
            }

            wallPlaneInfo::wallPlaneInfo_insert
            (
                patchNames[patchI],
                patchNVec,
                planePoint,
                patchVertices
            );

            Info<< " -- collisionPatch " << patchNames[patchI]
                << " is treated as a finite polygon with "
                << patchVertices.size() << " vertices"
                << endl;
        }
        else if
        (
            finitePatch
        && patchIDic.found("minBound")
        && patchIDic.found("maxBound")
        )
        {
            minBound = patchIDic.lookup("minBound");
            maxBound = patchIDic.lookup("maxBound");

            wallPlaneInfo::wallPlaneInfo_insert
            (
                patchNames[patchI],
                patchNVec,
                planePoint,
                true,
                minBound,
                maxBound
            );

            Info<< " -- collisionPatch " << patchNames[patchI]
                << " is treated as finite patch"
                << " minBound " << minBound
                << " maxBound " << maxBound
                << endl;
       }
        else
       {
           if
            (
               finitePatch
            && !patchIDic.found("vertices")
            && (!patchIDic.found("minBound") || !patchIDic.found("maxBound"))
            )
            {
                Info<< " -- finitePatch requested for collisionPatch "
                    << patchNames[patchI]
                    << " but neither vertices nor minBound/maxBound "
                    << "is available. "
                    << "Treating it as an infinite wall."
                    << endl;
            }

            wallPlaneInfo::wallPlaneInfo_insert
            (
                patchNames[patchI],
                patchNVec,
                planePoint
            );
        }

        if
        (
            wallPlaneInfo::getWallFiniteInfo().found(patchNames[patchI])
         && wallPlaneInfo::getWallFiniteInfo()[patchNames[patchI]]
        )
        {
            // Construct once during dictionary parsing so malformed,
            // non-coplanar, or non-convex patches fail before body creation.
            (void)finiteWallGeometry::lookup(patchNames[patchI]);

            if
            (
                wallPlaneInfo::usesLegacyAxisAlignedFinitePath
                (
                    patchNames[patchI]
                )
            )
            {
                Info<< " -- finite-wall contact path: Git-main "
                    << "axis-aligned rectangular fast path" << endl;
            }
            else
            {
                Info<< " -- finite-wall contact path: general polygon path"
                    << endl;
            }
        }

        wallMatInfo::wallMatInfo_insert
        (
            patchNames[patchI],
            materialProperties::getMatProps()[patchMaterial]
        );

        if (patchIDic.isDict("motion"))
        {
            const dictionary motionDic(patchIDic.subDict("motion"));
            const word motionType(motionDic.lookup("type"));

            if (motionType == "meshPatchTranslation")
            {
                const word sourcePatch(motionDic.lookup("patch"));

                wallMotionInfo::insert
                (
                    patchNames[patchI],
                    sourcePatch,
                    planePoint,
                    mesh_.time().timeIndex()
                );

                Info<< " -- collisionPatch " << patchNames[patchI]
                    << " follows translating mesh patch " << sourcePatch
                    << endl;
            }
            else
            {
                FatalIOErrorInFunction(HFDIBDEMDict_)
                    << "Unsupported motion type '" << motionType
                    << "' for collisionPatch " << patchNames[patchI] << nl
                    << "Only meshPatchTranslation is implemented."
                    << exit(FatalIOError);
            }
        }

        if (patchIDic.isDict("supportLimit"))
        {
            const dictionary supportDic(patchIDic.subDict("supportLimit"));
            const word supportType(supportDic.lookup("type"));
            const word leaderWall(supportDic.lookup("wall"));
            const word followedBound(supportDic.lookup("bound"));

            if (supportType != "followWall")
            {
                FatalIOErrorInFunction(HFDIBDEMDict_)
                    << "Unsupported supportLimit type '" << supportType
                    << "' for collisionPatch " << patchNames[patchI] << nl
                    << "Only followWall is implemented."
                    << exit(FatalIOError);
            }

            if (followedBound != "min" && followedBound != "max")
            {
                FatalIOErrorInFunction(HFDIBDEMDict_)
                    << "supportLimit bound must be min or max for "
                    << patchNames[patchI]
                    << exit(FatalIOError);
            }

            wallSupportLeader_.insert(patchNames[patchI], leaderWall);
            wallSupportBound_.insert(patchNames[patchI], followedBound);
        }
    }

    const List<string> supportWalls(wallSupportLeader_.sortedToc());

    forAll(supportWalls, wallI)
    {
        const string& followerWall = supportWalls[wallI];
        const string& leaderWall = wallSupportLeader_[followerWall];

        if (!wallMotionInfo::isMoving(leaderWall))
        {
            FatalIOErrorInFunction(HFDIBDEMDict_)
                << "collisionPatch " << followerWall
                << " follows wall " << leaderWall
                << ", but that wall has no meshPatchTranslation motion."
                << exit(FatalIOError);
        }

        if
        (
            !wallPlaneInfo::getWallFiniteInfo().found(followerWall)
         || !wallPlaneInfo::getWallFiniteInfo()[followerWall]
        )
        {
            FatalIOErrorInFunction(HFDIBDEMDict_)
                << "supportLimit requires finitePatch true for "
                << followerWall
                << exit(FatalIOError);
        }

        const vector& leaderNormal =
            wallPlaneInfo::getWallPlaneInfo()[leaderWall][0];

        const label supportDirection =
            axisAlignedWallDirection(leaderNormal);

        if (supportDirection < 0)
        {
            FatalIOErrorInFunction(HFDIBDEMDict_)
                << "supportLimit leader wall " << leaderWall
                << " must translate along one Cartesian axis. nVec is "
                << leaderNormal << "."
                << exit(FatalIOError);
        }

        if
        (
            wallPlaneInfo::getWallPatchVerticesInfo().found(followerWall)
        )
        {
            const vector followerNormal =
                wallPlaneInfo::getWallPlaneInfo()[followerWall][0]
               /mag(wallPlaneInfo::getWallPlaneInfo()[followerWall][0]);

            const vector leaderNormalHat = leaderNormal/mag(leaderNormal);

            if (mag(followerNormal & leaderNormalHat) > 1e-8)
            {
                FatalIOErrorInFunction(HFDIBDEMDict_)
                    << "polygonal supportLimit follower " << followerWall
                    << " surface must be parallel to the leader motion "
                    << "direction. Follower nVec " << followerNormal
                    << " is not perpendicular to leader nVec "
                    << leaderNormalHat << "."
                    << exit(FatalIOError);
            }

            const pointField& followerVertices =
                wallPlaneInfo::getWallPatchVerticesInfo()[followerWall];

            const vector& minBound =
                wallPlaneInfo::getWallMinBoundInfo()[followerWall];

            const vector& maxBound =
                wallPlaneInfo::getWallMaxBoundInfo()[followerWall];

            const scalar supportSpan =
                maxBound[supportDirection] - minBound[supportDirection];

            const scalar supportTolerance = max
            (
                scalar(1e-12),
                scalar(1e-10)*max(mag(maxBound - minBound), scalar(1))
            );

            if (supportSpan <= supportTolerance)
            {
                FatalIOErrorInFunction(HFDIBDEMDict_)
                    << "polygonal supportLimit follower " << followerWall
                    << " has no extent along leader direction "
                    << supportDirection << "."
                    << exit(FatalIOError);
            }

            label minCapVertices = 0;
            label maxCapVertices = 0;

            forAll(followerVertices, vertexI)
            {
                const scalar coordinate =
                    followerVertices[vertexI][supportDirection];

                if
                (
                    mag(coordinate - minBound[supportDirection])
                 <= supportTolerance
                )
                {
                    minCapVertices++;
                }
                else if
                (
                    mag(coordinate - maxBound[supportDirection])
                 <= supportTolerance
                )
                {
                    maxCapVertices++;
                }
                else
                {
                    FatalIOErrorInFunction(HFDIBDEMDict_)
                        << "polygonal supportLimit follower "
                        << followerWall << " must be a two-cap extrusion "
                        << "along direction " << supportDirection << ". "
                        << "Vertex " << followerVertices[vertexI]
                        << " lies on neither cap."
                        << exit(FatalIOError);
                }
            }

            if (minCapVertices < 2 || maxCapVertices < 2)
            {
                FatalIOErrorInFunction(HFDIBDEMDict_)
                    << "polygonal supportLimit follower " << followerWall
                    << " needs at least two vertices on each support cap. "
                    << "Found " << minCapVertices << " and "
                    << maxCapVertices << "."
                    << exit(FatalIOError);
            }

            Info<< " -- polygonal collisionPatch " << followerWall
                << " safely follows " << leaderWall
                << " on its " << wallSupportBound_[followerWall]
                << " support cap" << endl;
        }
    }

    resetMovingWallsFromMesh();

    if(demDic.found("cyclicPatches"))
    {
        Info << "CyclicPatches Found " << endl;
        dictionary cyclicPatchDic = demDic.subDict("cyclicPatches");
        List<word> cyclicPatchNames = cyclicPatchDic.toc();
        forAll(cyclicPatchNames, patchI)
        {
            vector patchNVec = cyclicPatchDic.subDict(cyclicPatchNames[patchI]).lookup("nVec");
            vector planePoint = cyclicPatchDic.subDict(cyclicPatchNames[patchI]).lookup("planePoint");
            word neighbourPatch = cyclicPatchDic.subDict(cyclicPatchNames[patchI]).lookup("neighbourPatch");

            cyclicPlaneInfo::insert(
                cyclicPatchNames[patchI],
                patchNVec,
                planePoint,
                neighbourPatch
            );
        }
        Info << "CyclicPatches  " <<  cyclicPatchNames <<endl;
    }

    if (HFDIBDEMDict_.found("geometricD"))
    {
        geometricD = HFDIBDEMDict_.lookup("geometricD");
    }
    else
    {
        geometricD = mesh_.geometricD();
    }

    forAll (geometricD, direction)
    {
        if (geometricD[direction] == -1)
        {
            case3D = false;
            emptyDir[direction] = 1;
            emptyDim = direction;
            break;
        }
    }

    if (HFDIBDEMDict_.isDict("virtualMesh"))
    {
        dictionary vMDic = HFDIBDEMDict_.subDict("virtualMesh");
        virtualMeshLevel::setVirtualMeshLevel(readScalar(vMDic.lookup("level")),readScalar(vMDic.lookup("charCellSize")));
        Info <<" -- VirtMesh Decomposition Level is set to        : "<< virtualMeshLevel::getVirtualMeshLevel() << endl;
        Info <<" -- VirtMesh charCellSize for boundary is set to  : "<< virtualMeshLevel::getCharCellSize() << endl;

    }
    else
    {
        virtualMeshLevel::setVirtualMeshLevel(1,1);
        Info <<" -- VirtMesh Decomposition Level is set to        : "<< virtualMeshLevel::getVirtualMeshLevel() << endl;
        Info <<" -- VirtMesh charCellSize for boundary is set to  : "<< virtualMeshLevel::getCharCellSize() << endl;

    }

    recordOutDir_ = mesh_.time().rootPath() + "/" + mesh_.time().globalCaseName() + "/bodiesInfo";
}
//---------------------------------------------------------------------------//
openHFDIBDEM::~openHFDIBDEM()
{}
//---------------------------------------------------------------------------//
vector openHFDIBDEM::movingWallPatchPlanePoint
(
    const string& wallName
) const
{
    const wallMotionState& motionState = wallMotionInfo::state(wallName);
    const word& sourcePatch = motionState.sourcePatch();
    const label patchId = mesh_.boundaryMesh().findPatchID(sourcePatch);

    if (patchId < 0)
    {
        FatalErrorInFunction
            << "Cannot find mesh boundary patch '" << sourcePatch
            << "' for moving DEM wall '" << wallName << "'."
            << exit(FatalError);
    }

    const vectorField& patchCf = mesh_.Cf().boundaryField()[patchId];
    const vectorField& patchSf = mesh_.Sf().boundaryField()[patchId];

    scalar patchArea = 0;
    vector areaWeightedCenter(vector::zero);
    vector areaVector(vector::zero);

    forAll(patchSf, faceI)
    {
        const scalar faceArea = mag(patchSf[faceI]);

        patchArea += faceArea;
        areaWeightedCenter += faceArea*patchCf[faceI];
        areaVector += patchSf[faceI];
    }

    reduce(patchArea, sumOp<scalar>());
    reduce(areaWeightedCenter, sumOp<vector>());
    reduce(areaVector, sumOp<vector>());

    if (patchArea <= VSMALL || mag(areaVector) <= VSMALL)
    {
        FatalErrorInFunction
            << "Moving DEM wall '" << wallName << "' is linked to patch '"
            << sourcePatch << "', but its global area is zero."
            << exit(FatalError);
    }

    const vector planePoint(areaWeightedCenter/patchArea);
    const vector patchNormal(areaVector/mag(areaVector));

    const vector configuredNormal
    (
        wallPlaneInfo::getWallPlaneInfo()[wallName][0]
    );

    if (mag(configuredNormal) <= VSMALL)
    {
        FatalErrorInFunction
            << "Moving DEM wall '" << wallName << "' has a zero nVec."
            << exit(FatalError);
    }

    const vector normalHat(configuredNormal/mag(configuredNormal));

    if ((normalHat & patchNormal) < 1.0 - 1e-6)
    {
        FatalErrorInFunction
            << "Normal mismatch for moving DEM wall '" << wallName << "'." << nl
            << "Configured nVec: " << normalHat << nl
            << "Mesh patch normal: " << patchNormal << nl
            << "Source patch: " << sourcePatch
            << exit(FatalError);
    }

    scalar maxPlaneDistance = 0;

    forAll(patchCf, faceI)
    {
        maxPlaneDistance = max
        (
            maxPlaneDistance,
            mag((patchCf[faceI] - planePoint) & normalHat)
        );
    }

    reduce(maxPlaneDistance, maxOp<scalar>());

    const scalar planeTolerance =
        max(scalar(1e-10), scalar(1e-8)*mag(mesh_.bounds().span()));

    if (maxPlaneDistance > planeTolerance)
    {
        FatalErrorInFunction
            << "Mesh patch '" << sourcePatch << "' for moving DEM wall '"
            << wallName << "' is not planar within tolerance "
            << planeTolerance << ". Maximum distance is "
            << maxPlaneDistance << "."
            << exit(FatalError);
    }

    return planePoint;
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::setMovingWallsAtFraction(const scalar fraction)
{
    const scalar alpha = min(max(fraction, scalar(0)), scalar(1));
    const List<string> movingWalls(wallMotionInfo::all().sortedToc());

    forAll(movingWalls, wallI)
    {
        const string& wallName = movingWalls[wallI];
        const wallMotionState& motionState = wallMotionInfo::state(wallName);

        const vector planePoint =
            (1.0 - alpha)*motionState.previousPlanePoint()
          + alpha*motionState.nextPlanePoint();

        wallPlaneInfo::setWallPlanePoint(wallName, planePoint);

        if
        (
            wallPlaneInfo::getWallFiniteInfo().found(wallName)
         && wallPlaneInfo::getWallFiniteInfo()[wallName]
         && !wallPlaneInfo::getWallPatchVerticesInfo().found(wallName)
        )
        {
            vector minBound =
                wallPlaneInfo::getWallMinBoundInfo()[wallName];

            vector maxBound =
                wallPlaneInfo::getWallMaxBoundInfo()[wallName];

            const label normalDirection = dominantWallDirection
            (
                wallPlaneInfo::getWallPlaneInfo()[wallName][0]
            );

            // The finite-wall algorithm uses only tangential bounds.  Keeping
            // the normal components on the moving plane makes the registry
            // geometrically self-consistent without altering that algorithm.
            minBound[normalDirection] = planePoint[normalDirection];
            maxBound[normalDirection] = planePoint[normalDirection];

            wallPlaneInfo::setWallFiniteBounds
            (
                wallName,
                minBound,
                maxBound
            );
        }
    }

    const List<string> followerWalls(wallSupportLeader_.sortedToc());

    forAll(followerWalls, wallI)
    {
        const string& followerWall = followerWalls[wallI];
        const string& leaderWall = wallSupportLeader_[followerWall];

        const vector& leaderPoint =
            wallPlaneInfo::getWallPlaneInfo()[leaderWall][1];

        const label leaderNormalDirection = dominantWallDirection
        (
            wallPlaneInfo::getWallPlaneInfo()[leaderWall][0]
        );

        vector minBound =
            wallPlaneInfo::getWallMinBoundInfo()[followerWall];

        vector maxBound =
            wallPlaneInfo::getWallMaxBoundInfo()[followerWall];

        const scalar supportTolerance = max
        (
            scalar(1e-12),
            scalar(1e-10)*max(mag(maxBound - minBound), scalar(1))
        );

        if (wallSupportBound_[followerWall] == "max")
        {
            if
            (
                leaderPoint[leaderNormalDirection]
             <= minBound[leaderNormalDirection] + supportTolerance
            )
            {
                FatalErrorInFunction
                    << "Moving support wall " << leaderWall
                    << " crossed the fixed cap of follower "
                    << followerWall << "."
                    << exit(FatalError);
            }

            maxBound[leaderNormalDirection] =
                leaderPoint[leaderNormalDirection];
        }
        else
        {
            if
            (
                leaderPoint[leaderNormalDirection]
             >= maxBound[leaderNormalDirection] - supportTolerance
            )
            {
                FatalErrorInFunction
                    << "Moving support wall " << leaderWall
                    << " crossed the fixed cap of follower "
                    << followerWall << "."
                    << exit(FatalError);
            }

            minBound[leaderNormalDirection] =
                leaderPoint[leaderNormalDirection];
        }

        wallPlaneInfo::setWallFiniteBounds
        (
            followerWall,
            minBound,
            maxBound
        );
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::resetMovingWallsFromMesh()
{
    const List<string> movingWalls(wallMotionInfo::all().sortedToc());

    forAll(movingWalls, wallI)
    {
        const string& wallName = movingWalls[wallI];
        const vector planePoint = movingWallPatchPlanePoint(wallName);

        wallMotionState& motionState = wallMotionInfo::state(wallName);
        motionState.setPreviousPlanePoint(planePoint);
        motionState.setNextPlanePoint(planePoint);
        motionState.setVelocity(vector::zero);
        motionState.setTimeIndex(mesh_.time().timeIndex());

        Info<< " -- initialized moving DEM wall " << wallName
            << " from patch " << motionState.sourcePatch()
            << " at " << planePoint << endl;
    }

    setMovingWallsAtFraction(1.0);
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::updateMovingWallsFromMesh()
{
    const List<string> movingWalls(wallMotionInfo::all().sortedToc());
    const label currentTimeIndex = mesh_.time().timeIndex();
    const scalar deltaTime = mesh_.time().deltaT().value();

    forAll(movingWalls, wallI)
    {
        const string& wallName = movingWalls[wallI];
        wallMotionState& motionState = wallMotionInfo::state(wallName);

        if (motionState.timeIndex() != currentTimeIndex)
        {
            motionState.setPreviousPlanePoint
            (
                motionState.nextPlanePoint()
            );
            motionState.setTimeIndex(currentTimeIndex);
        }

        const vector nextPlanePoint = movingWallPatchPlanePoint(wallName);

        const vector displacement =
            nextPlanePoint - motionState.previousPlanePoint();

        const vector normal =
            wallPlaneInfo::getWallPlaneInfo()[wallName][0]
           /mag(wallPlaneInfo::getWallPlaneInfo()[wallName][0]);

        const vector tangentialDisplacement =
            displacement - normal*(displacement & normal);

        const scalar motionTolerance =
            max(scalar(1e-10), scalar(1e-8)*mag(mesh_.bounds().span()));

        if (mag(tangentialDisplacement) > motionTolerance)
        {
            FatalErrorInFunction
                << "Moving DEM wall '" << wallName
                << "' has tangential displacement "
                << tangentialDisplacement << "." << nl
                << "Only translation along the fixed wall normal is supported."
                << exit(FatalError);
        }

        motionState.setNextPlanePoint(nextPlanePoint);

        if (deltaTime > VSMALL)
        {
            motionState.setVelocity
            (
                normal*(displacement & normal)/deltaTime
            );
        }
        else
        {
            motionState.setVelocity(vector::zero);
        }
    }

    // CFD and body reconstruction use the end-of-step mesh.  DEM contact
    // later interpolates back through this same interval.
    setMovingWallsAtFraction(1.0);
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::writeMovingWallDEMForces
(
    const List<string>& wallNames,
    const List<vector>& wallImpulses,
    const scalar deltaTime
) const
{
    if (!Pstream::master() || wallNames.size() == 0 || deltaTime <= VSMALL)
    {
        return;
    }

    const fileName caseDir
    (
        mesh_.time().rootPath()/mesh_.time().globalCaseName()
    );

    const fileName postDir(caseDir/"postProcessing");
    const fileName forceDir(postDir/"movingWallDEMForces");
    const fileName forceFile(forceDir/"force.dat");

    if (!isDir(postDir))
    {
        mkDir(postDir);
    }

    if (!isDir(forceDir))
    {
        mkDir(forceDir);
    }

    const bool writeHeader = !isFile(forceFile);
    std::ofstream output(forceFile.c_str(), std::ios::out | std::ios::app);

    if (!output.good())
    {
        FatalErrorInFunction
            << "Cannot open moving-wall DEM force file " << forceFile
            << exit(FatalError);
    }

    output << std::setprecision(12);

    if (writeHeader)
    {
        output << "# Time wall Px Py Pz Ux Uy Uz Fx Fy Fz" << std::endl;
        output << "# Force is the DEM reaction on the wall, averaged over the CFD step."
               << std::endl;
    }

    forAll(wallNames, wallI)
    {
        const wallMotionState& motionState =
            wallMotionInfo::state(wallNames[wallI]);

        const vector& planePoint = motionState.nextPlanePoint();
        const vector& wallVelocity = motionState.velocity();
        const vector meanForce(wallImpulses[wallI]/deltaTime);

        output << mesh_.time().value() << ' '
               << wallNames[wallI] << ' '
               << planePoint[0] << ' '
               << planePoint[1] << ' '
               << planePoint[2] << ' '
               << wallVelocity[0] << ' '
               << wallVelocity[1] << ' '
               << wallVelocity[2] << ' '
               << meanForce[0] << ' '
               << meanForce[1] << ' '
               << meanForce[2] << std::endl;
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::assignTccBodyIds()
{
    if (!recordTccLifetimes_) return;

    while (tccBodyIds_.size() < static_cast<std::size_t>(immersedBodies_.size()))
    {
        if (lastTccBodyId_ == std::numeric_limits<label>::max())
        {
            FatalErrorInFunction << "TCC body ID overflow" << exit(FatalError);
        }
        tccBodyIds_.push_back(++lastTccBodyId_);
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::observeInitialTcc()
{
    // Called after startup mesh refinement, either at the initial snapshot or
    // just before the first createBodies(), while the initial positions stand.
    if (!tccNeedsInitialSample_) return;
    observeTcc(tccLastTime_, tccLastTime_ == 0);
    tccNeedsInitialSample_ = false;
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::observeTccRosterChanges()
{
    if (!recordTccLifetimes_ || !Pstream::master()) return;

    // Slots only append, and switchActiveOff() permanently retires a slot.
    // At a CFD boundary, insertion/deactivation precedes the first DEM move.
    if (immersedBodies_.size() == tccLastSlots_)
    {
        label active = 0;
        forAll(immersedBodies_, i)
        {
            if (immersedBodies_[i].getIsActive()) ++active;
        }
        if (active == tccLastActive_) return;
    }
    observeTcc(tccLastTime_);
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::observeSolvedTcc
(
    const double sampleTime,
    const DynamicList<TccContact>& localContacts
)
{
    // Only the rank that solved a subcontact owns its normal and tangential
    // components. Gather once to the writer; particle positions are replicated.
    TccRankContacts contacts(Pstream::nProcs());
    contacts[Pstream::myProcNo()] = localContacts;
    if (Pstream::parRun()) Pstream::gatherList(contacts);
    if (Pstream::master()) observeTcc(sampleTime, true, &contacts);
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::observeTcc
(
    const double sampleTime,
    const bool knownBirths,
    const TccRankContacts* contacts
)
{
    // The master advances all body geometry, which is then mirrored to every
    // rank. The DEM neighbor list has a different cutoff than the TCC graph.
    if (!recordTccLifetimes_ || !Pstream::master()) return;

    try
    {
        std::vector<standardTcc::Particle> particles;
        std::vector<double> diameters;
        const bool needsReference = tccAnalysis_->lifetime.referenceDiameter == 0;
        const label previousActive = tccLastActive_;
        const standardTcc::BodyId previousMaxId = tccAnalysis_->lifetime.maxBodyId();
        particles.reserve(immersedBodies_.size());

        forAll(immersedBodies_, i)
        {
            immersedBody& body = immersedBodies_[i];
            if (!body.getIsActive()) continue;

            const standardTcc::BodyId id = tccBodyIds_[i];
            geomModel& geometry = body.getGeomModel();
            const vector p = geometry.getCoM();
            particles.push_back({id, {{p.x(), p.y(), p.z()}}});

            if (needsReference)
            {
                bool inReference = true;
                if (tccReferenceBounded_)
                {
                    // Match analyze_standard_tcc.py's inclusive BOUND_EPS in metres.
                    for (int d = 0; d < 3; ++d)
                    {
                        if (p[d] < tccReferenceMin_[d] - 1e-12 ||
                            p[d] > tccReferenceMax_[d] + 1e-12)
                        {
                            inReference = false;
                            break;
                        }
                    }
                }
                if (!inReference) continue;
                const double volume = geometry.geometricVolume();
                if (!(volume > 0) || !std::isfinite(volume))
                {
                    throw std::runtime_error("No positive geometric volume for TCC body "
                        + std::to_string(id));
                }
                diameters.push_back(std::cbrt(6.0*volume/constant::mathematical::pi));
            }
        }

        // Freeze the scale when a body first occupies the reference region. A
        // later injection, outlet loss or restart must not change the cutoff.
        if (!diameters.empty())
        {
            std::sort(diameters.begin(), diameters.end());
            const std::size_t middle = diameters.size()/2;
            tccAnalysis_->lifetime.referenceDiameter =
                0.5*(diameters[middle] + diameters[(diameters.size()-1)/2]);
        }

        const auto byId = [](const standardTcc::Particle& a, const standardTcc::Particle& b)
        {
            return a.id < b.id;
        };
        if (!std::is_sorted(particles.begin(), particles.end(), byId))
        {
            std::sort(particles.begin(), particles.end(), byId);
        }

        tccLastSlots_ = immersedBodies_.size();
        tccLastActive_ = static_cast<label>(particles.size());
        tccLastTime_ = sampleTime;
        tccAnalysis_->lifetime.updateMaxBodyId(lastTccBodyId_);
        const auto emit = [this](const standardTcc::LifetimeEvent& event)
        {
            if (event.exited) tccAnalysis_->exits.append(event);
            else tccAnalysis_->events.append(event);
        };
        if (tccAnalysis_->lifetime.referenceDiameter == 0)
        {
            // No particle has yet occupied the reference region.
            const auto unavailable = [](const standardTcc::Motif&, double&) { return false; };
            tccAnalysis_->lifetime.observe(sampleTime, {}, {}, unavailable, emit, knownBirths);
            return;
        }
        const auto& motifs = tccAnalysis_->detector.classify
        (
            particles, standardTcc::BOND_CUTOFF_FACTOR*tccAnalysis_->lifetime.referenceDiameter
        );
        // A solved step with no resolved contacts has measured zero external
        // load. At startup and at an instantaneous roster change no contact
        // solve has occurred for this configuration.
        std::unique_ptr<standardTcc::CompressionFrame> frame;
        if ((contacts || tccAnalysis_->poreRisk) && !motifs.empty())
        {
            frame.reset(new standardTcc::CompressionFrame(particles));
        }
        if (contacts && frame)
        {
            for (const auto& rankContacts : *contacts)
            {
                for (const auto& contact : rankContacts)
                {
                    const auto& ids = contact.first();
                    const vector& force = contact.second();
                    const standardTcc::Point f = {{force.x(), force.y(), force.z()}};
                    if (ids.second() == -1) frame->addWall(ids.first(), f);
                    else frame->addPair(ids.first(), ids.second(), f);
                }
            }
        }
        const auto readCm = [&frame, contacts](const standardTcc::Motif& motif, double& value)
        {
            if (!frame || !contacts) return false;
            value = frame->compression(motif);
            return std::isfinite(value);
        };
        const auto inPore = [this, &frame](const standardTcc::Motif& motif)
        {
            return tccAnalysis_->poreRisk && frame
                && frame->centroidInBox(motif, tccAnalysis_->poreMin, tccAnalysis_->poreMax);
        };
        if (tccAnalysis_->detector.topologyUnchanged())
        {
            tccAnalysis_->lifetime.advanceUnchanged(sampleTime, readCm, inPore);
            return;
        }

        std::set<standardTcc::BodyId> present;
        for (const auto& p : particles) present.insert(present.end(), p.id);
        if (needsReference && previousActive >= 4 && knownBirths && sampleTime > 0)
        {
            // A nonempty system could have contained motifs before we knew
            // the length scale. Members first injected now still have a known
            // birth; sorted member IDs put the newest ID at the end.
            standardTcc::Motifs preexisting;
            for (const auto& motif : motifs)
            {
                const int n = standardTcc::memberCount(motif.kind);
                if (n <= previousActive && motif.ids[n-1] <= previousMaxId)
                    preexisting.insert(motif);
            }
            tccAnalysis_->lifetime.observe(sampleTime, preexisting, present, readCm, emit, false, inPore);
        }
        tccAnalysis_->lifetime.observe(sampleTime, motifs, present, readCm, emit, knownBirths, inPore);
    }
    catch (const std::exception& e)
    {
        FatalErrorInFunction << "TCC at " << sampleTime << " s: "
            << e.what() << exit(FatalError);
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::openTccEventLog(const bool startTime0)
{
    if (!recordTccLifetimes_ || !Pstream::master()) return;
    const fileName caseDir(mesh_.time().rootPath()/mesh_.time().globalCaseName());
    const fileName outputDir(caseDir/"postProcessing");
    mkDir(outputDir);
    const fileName path(outputDir/"tccLifetimeEvents.csv");
    const fileName exitPath(outputDir/"tccLifetimeExits.csv");
    try
    {
        if (startTime0)
        {
            tccAnalysis_->events.openNew(path.c_str());
            tccAnalysis_->exits.openNew(exitPath.c_str());
        }
        else
        {
            if (tccRestored_)
                tccAnalysis_->events.resume(path.c_str(), tccAnalysis_->lifetime.restoredOffset());
            else tccAnalysis_->events.resumeLegacy(path.c_str(), mesh_.time().value());

            const auto offset = tccAnalysis_->lifetime.restoredExitOffset();
            if (tccRestored_ && offset > 0) tccAnalysis_->exits.resume(exitPath.c_str(), offset);
            else
            {
                tccAnalysis_->exits.resumeLegacy(exitPath.c_str(), mesh_.time().value());
                Info << "TCC: source snapshot has no previous exit-log checkpoint. "
                     << "Exit-aware survival data before " << mesh_.time().timeName()
                     << " are not guaranteed complete." << endl;
            }
        }
    }
    catch (const std::exception& e)
    {
        FatalErrorInFunction << "Opening " << path << ": " << e.what()
            << exit(FatalError);
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::writeTcc(const fileName& snapshotDir)
{
    if (!recordTccLifetimes_) return;
    // Close every rank's body dictionaries/STLs before committing the state
    // from which a later parallel run may resume.
    bool bodiesWritten = true;
    reduce(bodiesWritten, andOp<bool>());
    if (!Pstream::master()) return;

    const fileName directory(snapshotDir/"tccLifetime");
    mkDir(directory);
    try
    {
        tccAnalysis_->lifetime.dump(mesh_.time().value(), directory.c_str(),
            tccAnalysis_->events.snapshotOffset(), tccAnalysis_->exits.snapshotOffset());
    }
    catch (const std::exception& e)
    {
        FatalErrorInFunction << "Writing " << directory << ": " << e.what()
            << exit(FatalError);
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::restoreTcc(const fileName& snapshotDir)
{
    if (!recordTccLifetimes_) return;

    if (Pstream::master())
    {
        const fileName directory(snapshotDir/"tccLifetime");
        try
        {
            tccRestored_ = tccAnalysis_->lifetime.restore
            (
                directory.c_str(), mesh_.time().value(),
                [this](double stamp)
                {
                    return Time::timeName(stamp) == mesh_.time().timeName();
                }
            );
            if (!tccRestored_ && isDir(directory))
            {
                throw std::runtime_error("TCC directory exists but its checkpoint is missing");
            }
            if (tccAnalysis_->lifetime.maxBodyId() > std::numeric_limits<label>::max())
            {
                throw std::runtime_error("Checkpoint TCC ID exceeds the solver label width");
            }
            lastTccBodyId_ = static_cast<label>(tccAnalysis_->lifetime.maxBodyId());
        }
        catch (const std::exception& e)
        {
            FatalErrorInFunction << "Restarting from " << directory << ": "
                << e.what() << exit(FatalError);
        }
    }
    Pstream::scatter(tccRestored_);
    Pstream::scatter(lastTccBodyId_);
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::initialize
(
    volScalarField& body,
    volVectorField& U,
    volScalarField& refineF,
    label recomputeM0,
    word runTime
)
{
    if(HFDIBDEMDict_.found("outputSetup"))
    {
        dictionary outputDic = HFDIBDEMDict_.subDict("outputSetup");
        bool basicOutput = readBool(outputDic.lookup("basic"));
        bool iBoutput = readBool(outputDic.lookup("iB"));
        bool DEMoutput = readBool(outputDic.lookup("DEM"));
        bool addModelOutput = readBool(outputDic.lookup("addModel"));
        bool parallelDEMOutput = readBool(outputDic.lookup("parallelDEM"));

        word addModelVerbosity("verbose");
        if (outputDic.found("addModelVerbosity"))
        {
            addModelVerbosity = word(outputDic.lookup("addModelVerbosity"));
        }

        if
        (
            addModelVerbosity != "verbose"
         && addModelVerbosity != "summary"
         && addModelVerbosity != "silent"
        )
        {
            FatalIOErrorInFunction(outputDic)
                << "Unknown addModelVerbosity '" << addModelVerbosity << "'. "
                << "Valid values are verbose, summary, and silent."
                << exit(FatalIOError);
        }

        const bool addModelDetailOutput
        (
            addModelOutput && addModelVerbosity == "verbose"
        );
        const bool addModelSummaryOutput
        (
            addModelOutput && addModelVerbosity != "silent"
        );

        InfoH.setOutput(
            basicOutput,
            iBoutput,
            DEMoutput,
            addModelDetailOutput,
            parallelDEMOutput,
            addModelSummaryOutput
        );
    }

    preCalculateCellPoints();

    if(HFDIBDEMDict_.found("interpolationSchemes"))
    {
        HFDIBinterpDict_ = HFDIBDEMDict_.subDict("interpolationSchemes");

        if(HFDIBinterpDict_.found("method"))
        {
            word intMethod = HFDIBinterpDict_.lookup("method");

            if(intMethod == "leastSquares")
            {
                dictionary lsCoeffsDict
                    = HFDIBinterpDict_.subDict("leastSquaresCoeffs");
                ibInterp_.set(new leastSquaresInt(
                    mesh_,
                    readScalar(lsCoeffsDict.lookup("distFactor")),
                    readScalar(lsCoeffsDict.lookup("radiusFactor")),
                    readScalar(lsCoeffsDict.lookup("angleFactor")),
                    readScalar(lsCoeffsDict.lookup("maxCCRows"))
                ));
            }
            else if(intMethod == "line")
            {
                ibInterp_.set(new lineInt(HFDIBinterpDict_));
            }
        }
    }

    bool startTime0(runTime == "0");

    // initialize addModels
    addModels_.setSize(bodyNames_.size());
    immersedBodies_.setSize(0);                                         //on the fly creation
    refineF *= 0;
    recomputeM0_ = recomputeM0;

    if(!startTime0)
    {
        if(!isDir(recordOutDir_))
            mkDir(recordOutDir_);
        else
        {
            fileNameList entries(readDir(recordOutDir_,fileType::directory)); // OF version 8, For version 6 use fileName::DIRECTORY instead of fileType::directory
            scalar runTimeS(stod(runTime));
            forAll(entries,entry)
            {
                scalar dirTime(stod(entries[entry].name()));
                if(dirTime > runTimeS)
                {
                    word pathI(recordOutDir_ + "/" + entries[entry]);
                    rmDir(pathI);
                }
            }
        }

        restoreTcc(fileName(recordOutDir_)/runTime);
        restartSimulation(body, refineF, runTime);
        if (recordTccLifetimes_ && Pstream::master() && tccAnalysis_->poreRisk &&
            tccAnalysis_->lifetime.needsPoreSeed())
        {
            // A legacy snapshot can contain accurate episode ages/loads but
            // no pore flags. Use these restored, unmoved body coordinates for
            // the left endpoint of the first new substep.
            std::vector<standardTcc::Particle> particles;
            forAll(immersedBodies_, i)
            {
                if (!immersedBodies_[i].getIsActive()) continue;
                const vector p = immersedBodies_[i].getGeomModel().getCoM();
                particles.push_back({tccBodyIds_[i], {{p.x(), p.y(), p.z()}}});
            }
            const standardTcc::CompressionFrame positions(particles);
            tccAnalysis_->lifetime.seedPoreLocation([this, &positions](const standardTcc::Motif& motif)
            {
                return positions.centroidInBox(motif, tccAnalysis_->poreMin, tccAnalysis_->poreMax);
            });
        }
        tccLastSlots_ = tccLastActive_ = immersedBodies_.size();
        if (recordTccLifetimes_)
        {
            // Preserve the source snapshot: writing the newly compacted slots
            // into it would mix old and new body*.info/STL names.
            recordFirstTimeStep_ = false;
        }
    }
    else
    {
        if(!isDir(recordOutDir_))
            mkDir(recordOutDir_);
        else
        {
            rmDir(recordOutDir_);
            mkDir(recordOutDir_);
        }
    }

    #include "initializeAddModels.H"

    forAll (addModels_,modelI)
    {
        word bodyName(bodyNames_[modelI]);
        InfoH << basic_Info << "Creating immersed body based on: " << bodyName << endl;

        const label maxConsecutiveFailures
        (
            addModels_[modelI].maxConsecutiveFailures()
        );
        const label maxTotalAttempts
        (
            addModels_[modelI].maxTotalAttempts()
        );

        label consecutiveFailures(0);
        label totalAttempts(0);

        while
        (
            (maxConsecutiveFailures < 0
          || consecutiveFailures < maxConsecutiveFailures)
         && (maxTotalAttempts < 0 || totalAttempts < maxTotalAttempts)
         && immersedBodies_.size() < solverInfo::getNSolidsTreshnold()
         && addModels_[modelI].shouldAddBody(body)
        )
        {
            InfoH << addModel_Info << "addModel invoked action, trying to add new body" << endl;
            std::shared_ptr<geomModel> bodyGeomModel(addModels_[modelI].addBody(body, immersedBodies_));
            totalAttempts++;

            // initialize the immersed bodies
            if (addModels_[modelI].getBodyAdded())
            {
                label newIBSize(immersedBodies_.size()+1);
                label addIBPos(newIBSize - 1);
                immersedBodies_.setSize(newIBSize);

                InfoH << addModel_Info << "Trying to set immersedBodies" << endl;
                immersedBodies_.set
                (
                    addIBPos,
                    new immersedBody
                    (
                        bodyName,
                        mesh_,
                        HFDIBDEMDict_,
                        transportProperties_,
                        addIBPos,
                        recomputeM0_,
                        bodyGeomModel,
                        ibInterp_,
                        cellPoints_
                    )
                );
                immersedBodies_[addIBPos].createImmersedBody(body,refineF);
                immersedBodies_[addIBPos].computeBodyCharPars();
                if (immersedBodies_[addIBPos].getStartSynced())
                {
                    immersedBodies_[addIBPos].initSyncWithFlow(U);
                }
                verletList_.addBodyToVList(immersedBodies_[addIBPos]);
                addModels_[modelI].bodyRegistered(bodyName, body);
                InfoH << addModel_Info << "Body based on: " << bodyName << " successfully added" << endl;
                consecutiveFailures = 0;
            }
            else
            {
                consecutiveFailures++;
                InfoH << addModel_Info << "Body based on: "
                    << bodyName << " should have been added but was not "
                    << "(probably overlap with an already existing body)"
                    << endl;
            }
        }

        word stopReason("modelStopped");
        const bool completed(addModels_[modelI].targetReached());

        if (completed)
        {
            stopReason = "targetReached";
        }
        else if
        (
            maxConsecutiveFailures >= 0
         && consecutiveFailures >= maxConsecutiveFailures
        )
        {
            stopReason = "maxConsecutiveFailures";
        }
        else if (maxTotalAttempts >= 0 && totalAttempts >= maxTotalAttempts)
        {
            stopReason = "maxTotalAttempts";
        }
        else if
        (
            immersedBodies_.size()
         >= solverInfo::getNSolidsTreshnold()
        )
        {
            stopReason = "nSolidsInDomain";
        }

        addModels_[modelI].reportAdditionSummary(bodyName, body, stopReason);

        if (addModels_[modelI].strictCompletion() && !completed)
        {
            FatalErrorInFunction
                << "Addition model for body '" << bodyName
                << "' did not reach its target." << nl
                << "Stop reason: " << stopReason << nl
                << "Total attempts: " << totalAttempts << nl
                << "Consecutive failures: " << consecutiveFailures
                << exit(FatalError);
        }
    }

    verletList_.initialSorting();
    assignTccBodyIds();
    tccLastTime_ = mesh_.time().value();
    tccNeedsInitialSample_ = recordTccLifetimes_ && !tccRestored_;
    openTccEventLog(startTime0);
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::createBodies(volScalarField& body,volScalarField& refineF,const bool dynamicMesh)
{
    observeInitialTcc();
forAll (immersedBodies_,bodyId)
{
    if (immersedBodies_[bodyId].getIsActive())
    {
        immersedBodies_[bodyId].postContactUpdateBodyField
        (
            body,
            refineF,
            dynamicMesh
        );
    }
}

    DynamicList<scalar> particleMasses;
    DynamicList<label> particleCells;
    DynamicList<symmTensor> particleInertiaTensors;

    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            immersedBodies_[bodyId].syncImmersedBodyParralell1(body,refineF);
            if (immersedBodies_[bodyId].getGeomModel().isCluster())
            {
                clusterBody& cBody = dynamic_cast<clusterBody&>(immersedBodies_[bodyId].getGeomModel());
                std::vector<std::shared_ptr<geomModel>>& cBodies = cBody.getClusterBodies();
                for (auto& cB : cBodies)
                {
                    particleMasses.append(cB->getM());
                    particleCells.append(cB->getNCells());
                    particleInertiaTensors.append(cB->getI());
                }
            }
            else
            {
                particleMasses.append(immersedBodies_[bodyId].getGeomModel().getM());
                particleCells.append(immersedBodies_[bodyId].getGeomModel().getNCells());
                particleInertiaTensors.append(immersedBodies_[bodyId].getGeomModel().getI());
            }
        }
    }
    reduce(particleMasses,sumOp<List<scalar>>());
    reduce(particleCells,sumOp<List<label>>());
    reduce(particleInertiaTensors,sumOp<List<symmTensor>>());

    label bodyIndex(0);
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            if (immersedBodies_[bodyId].getGeomModel().isCluster())
            {
                clusterBody& cBody = dynamic_cast<clusterBody&>(immersedBodies_[bodyId].getGeomModel());
                std::vector<std::shared_ptr<geomModel>>& cBodies = cBody.getClusterBodies();
                for (auto& cB : cBodies)
                {
                    cB->setM(particleMasses[bodyIndex]);
                    cB->setNCells(particleCells[bodyIndex]);
                    cB->setI(particleInertiaTensors[bodyIndex]);
                    bodyIndex++;
                }
                cBody.setMassAndInertia();
            }
            else
            {
                immersedBodies_[bodyId].getGeomModel().setM(particleMasses[bodyIndex]);
                immersedBodies_[bodyId].getGeomModel().setNCells(particleCells[bodyIndex]);
                immersedBodies_[bodyId].getGeomModel().setI(particleInertiaTensors[bodyIndex]);
                bodyIndex++;
            }

            immersedBodies_[bodyId].syncImmersedBodyParralell2(body,refineF);
            immersedBodies_[bodyId].checkIfInDomain(body);
            immersedBodies_[bodyId].updateOldMovementVars();
        }
    }

    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            immersedBodies_[bodyId].chceckBodyOp();
        }
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::preUpdateBodies
(
    volScalarField& body,
    volVectorField& f
)
{
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            // create body or compute body-fluid coupling and estimate
            // potential contacts with walls
            immersedBodies_[bodyId].inContactWithStatic(false);

            immersedBodies_[bodyId].updateOldMovementVars();
            immersedBodies_[bodyId].printStats();
        }
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::postUpdateBodies
(
    volScalarField& body,
    volVectorField& f
)
{
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            immersedBodies_[bodyId].clearIntpInfo();
            immersedBodies_[bodyId].postPimpleUpdateImmersedBody(body,f);
        }
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::recreateBodies
(
    volScalarField& body,
    volScalarField& refineF,
    const bool dynamicMesh
)
{
    refineF *= 0;
    preCalculateCellPoints();
    forAll (addModels_,modelI)
    {
        addModels_[modelI].recreateBoundBox();
    }
forAll (immersedBodies_,bodyId)
{
    if (immersedBodies_[bodyId].getIsActive())
    {
        if (dynamicMesh)
        {
            immersedBodies_[bodyId].recreateBodyFieldDynamic
            (
                body,
                refineF
            );
        }
        else
        {
            immersedBodies_[bodyId].recreateBodyField
            (
                body,
                refineF
            );
        }
    }
}
    DynamicList<scalar> particleMasses;
    DynamicList<label> particleCells;
    DynamicList<symmTensor> particleInertiaTensors;
    
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            immersedBodies_[bodyId].syncImmersedBodyParralell1(body,refineF);
            if (immersedBodies_[bodyId].getGeomModel().isCluster())
            {
                clusterBody& cBody = dynamic_cast<clusterBody&>(immersedBodies_[bodyId].getGeomModel());
                std::vector<std::shared_ptr<geomModel>>& cBodies = cBody.getClusterBodies();
                for (auto& cB : cBodies)
                {
                    particleMasses.append(cB->getM());
                    particleCells.append(cB->getNCells());
                    particleInertiaTensors.append(cB->getI());
                }
            }
            else
            {
                particleMasses.append(immersedBodies_[bodyId].getGeomModel().getM());
                particleCells.append(immersedBodies_[bodyId].getGeomModel().getNCells());
                particleInertiaTensors.append(immersedBodies_[bodyId].getGeomModel().getI());
            }
        }
    }
    reduce(particleMasses,sumOp<List<scalar>>());
    reduce(particleCells,sumOp<List<label>>());
    reduce(particleInertiaTensors,sumOp<List<symmTensor>>());

    label bodyIndex(0);
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            if (immersedBodies_[bodyId].getGeomModel().isCluster())
            {
                clusterBody& cBody = dynamic_cast<clusterBody&>(immersedBodies_[bodyId].getGeomModel());
                std::vector<std::shared_ptr<geomModel>>& cBodies = cBody.getClusterBodies();
                for (auto& cB : cBodies)
                {
                    cB->setM(particleMasses[bodyIndex]);
                    cB->setNCells(particleCells[bodyIndex]);
                    cB->setI(particleInertiaTensors[bodyIndex]);
                    bodyIndex++;
                }
                cBody.setMassAndInertia();
            }
            else
            {
                immersedBodies_[bodyId].getGeomModel().setM(particleMasses[bodyIndex]);
                immersedBodies_[bodyId].getGeomModel().setNCells(particleCells[bodyIndex]);
                immersedBodies_[bodyId].getGeomModel().setI(particleInertiaTensors[bodyIndex]);
                bodyIndex++;
            }

            immersedBodies_[bodyId].syncImmersedBodyParralell2(body,refineF);
            immersedBodies_[bodyId].checkIfInDomain(body);
        }
    }
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            immersedBodies_[bodyId].checkIfInDomain(body);
            if(immersedBodies_[bodyId].getrecomputeM0() > 0)
            {
                immersedBodies_[bodyId].computeBodyCharPars();
                immersedBodies_[bodyId].recomputedM0();
            }
            InfoH << iB_Info << "-- body "
                << immersedBodies_[bodyId].getBodyId() << " Re-created" << endl;
        }
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::interpolateIB( volVectorField & V
                              ,volVectorField & Vs
                              ,volScalarField & body)
{
    if(ibInterp_.valid())
    {
        ibInterp_->resetInterpolator(V);
    }
    // reset imposed field
    Vs = V;

    // loop over all the immersed bodies
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            // update imposed field according to body
            immersedBodies_[bodyId].updateVectorField(Vs, V.name(),body);

            if(ibInterp_.valid())
            {
                ibInterp_->ibInterpolate
                (
                    immersedBodies_[bodyId].getIntpInfo(),
                    Vs,
                    immersedBodies_[bodyId].getUatIbPoints(),
                    mesh_
                );
            }
        }
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::collectContactOutput
(
    List<dictionary>& particleContacts,
    List<dictionary>& wallContacts
)
{
    // Only the rank that solved a contact owns its final substep data.
    // Communicate individual contacts at output times, not at every DEM step.
    // IDs are body-list indices internally; exported partner IDs are bodyIds.
    DynamicLabelList localIds;
    DynamicVectorList localValues;
    const label myProc = Pstream::myProcNo();

    // A historical table entry can survive removal from the Verlet list.
    // Follow exactly the active pair set evaluated in the last DEM substep.
    for (auto iter = verletList_.begin(); iter != verletList_.end(); ++iter)
    {
        const Tuple2<label, label> pair(iter->first, iter->second);
        if
        (
            !prtcInfoTable_.found(pair)
         || !immersedBodies_[pair.first()].getIsActive()
         || !immersedBodies_[pair.second()].getIsActive()
         ||
            (
                immersedBodies_[pair.first()].getbodyOperation() == 0
             && immersedBodies_[pair.second()].getbodyOperation() == 0
            )
        )
        {
            continue;
        }
        const unsigned pairHash = Hash<Tuple2<label, label>>()(pair);
        if (label(pairHash % unsigned(Pstream::nProcs())) != myProc)
        {
            continue;
        }

        prtContactInfo& contactInfo = prtcInfoTable_[pair]();
        for (const auto& contact : contactInfo.getPrtSCList())
        {
            if (!contact->getContactResolved())
            {
                continue;
            }
            localIds.append(pair.first());
            localIds.append(pair.second());
            localValues.append(contact->getNormalForce());
            localValues.append(contact->getTangentialForce());
            // The third vector keeps a common MPI record layout. Particle
            // contact points are not added to the requested output schema.
            localValues.append(vector::zero);
        }
    }

    forAll(immersedBodies_, bodyIndex)
    {
        immersedBody& body = immersedBodies_[bodyIndex];
        if
        (
            !body.getIsActive()
         || body.getbodyOperation() == 0
         || body.getBodyId() % Pstream::nProcs() != myProc
        )
        {
            continue;
        }
        for (const auto& contact : body.getWallCntInfo().getWallSCList())
        {
            if (!contact->getContactResolved())
            {
                continue;
            }
            localIds.append(bodyIndex);
            localIds.append(-1);
            localValues.append(contact->getNormalForce());
            localValues.append(contact->getTangentialForce());
            localValues.append(contact->getWallCntVars().contactCenter_);
        }
    }

    List<labelList> rankIds(Pstream::nProcs());
    List<vectorField> rankValues(Pstream::nProcs());
    rankIds[myProc] = localIds;
    rankValues[myProc] = localValues;
    Pstream::gatherList(rankIds);
    Pstream::scatterList(rankIds);
    Pstream::gatherList(rankValues);
    Pstream::scatterList(rankValues);

    labelList particleCounts(immersedBodies_.size(), 0);
    labelList wallCounts(immersedBodies_.size(), 0);
    forAll(rankIds, proc)
    {
        const labelList& ids = rankIds[proc];
        const vectorField& values = rankValues[proc];
        if (ids.size() % 2 || values.size() != 3*(ids.size()/2))
        {
            FatalErrorInFunction
                << "Inconsistent contact output received from rank " << proc
                << exit(FatalError);
        }
        for (label record = 0; record < ids.size()/2; ++record)
        {
            const label first = ids[2*record];
            const label second = ids[2*record + 1];
            if
            (
                first < 0 || first >= immersedBodies_.size()
             || second < -1 || second >= immersedBodies_.size()
             || second == first
            )
            {
                FatalErrorInFunction
                    << "Invalid body indices in contact output: "
                    << first << ' ' << second << exit(FatalError);
            }
            const vector& normal = values[3*record];
            const vector& tangential = values[3*record + 1];

            if (second == -1)
            {
                dictionary entry;
                entry.add("contactPoint", values[3*record + 2]);
                entry.add("normalForce", normal);
                entry.add("tangentialForce", tangential);
                wallContacts[first].add
                (
                    word("contact" + std::to_string(wallCounts[first]++)),
                    entry
                );
            }
            else
            {
                // Each body's file contains the force ON that body. Keep
                // both endpoint records, including contacts to static bodies.
                dictionary firstEntry;
                firstEntry.add("partnerId", immersedBodies_[second].getBodyId());
                firstEntry.add("normalForce", normal);
                firstEntry.add("tangentialForce", tangential);
                particleContacts[first].add
                (
                    word("contact" + std::to_string(particleCounts[first]++)),
                    firstEntry
                );

                dictionary secondEntry;
                secondEntry.add("partnerId", immersedBodies_[first].getBodyId());
                secondEntry.add("normalForce", -normal);
                secondEntry.add("tangentialForce", -tangential);
                particleContacts[second].add
                (
                    word("contact" + std::to_string(particleCounts[second]++)),
                    secondEntry
                );
            }
        }
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::writeBodiesInfo()
{
    observeInitialTcc();
    if(!recordSimulation_)
        return;

    const bool forceDataAvailable =
        forceSnapshotTimeIndex_ == mesh_.time().timeIndex();
    List<dictionary> particleContacts(immersedBodies_.size());
    List<dictionary> wallContacts(immersedBodies_.size());
    if (forceDataAvailable)
    {
        collectContactOutput(particleContacts, wallContacts);
    }

    word curOutDir(recordOutDir_ + "/" + mesh_.time().timeName());


    mkDir(curOutDir);
    mkDir(curOutDir +"/stlFiles");
    DynamicLabelList activeIB;
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            activeIB.append(bodyId);
        }
    }
    wordList bodyNames;
    scalar listZize(activeIB.size());
    label bodiesPerProc = ceil(listZize/Pstream::nProcs());
    InfoH << basic_Info << "Active IB listZize      : " << listZize<< endl;
    InfoH << basic_Info << "bodiesPerProc : " << bodiesPerProc<< endl;
    // Pout << "Processor "<< Pstream::myProcNo() << endl;

    for(int assignProc = Pstream::myProcNo()*bodiesPerProc; assignProc < min((Pstream::myProcNo()+1)*bodiesPerProc,activeIB.size()); assignProc++)
    {
        const label bodyId(activeIB[assignProc]);
        // Pout <<"Processor "<< Pstream::myProcNo() << " writes Body " << bodyId << endl;
        word path(curOutDir + "/body" + std::to_string(immersedBodies_[bodyId].getBodyId()) +".info");
        OFstream ofStream(path);
        IOobject outClass
            (
                path,
                mesh_,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            );
        IOdictionary outDict(outClass);

        outDict.writeHeader(ofStream);
        immersedBodies_[bodyId].recordBodyInfo
        (
            outDict, curOutDir, forceDataAvailable
        );
        if (recordTccLifetimes_)
        {
            outDict.set("tccBodyId", tccBodyIds_[bodyId]);
        }
        outDict.set("particleContacts", particleContacts[bodyId]);
        outDict.set("wallContacts", wallContacts[bodyId]);
        outDict.writeData(ofStream);
    }

    writeTcc(curOutDir);
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::updateDEM(volScalarField& body,volScalarField& refineF)
{
    observeTccRosterChanges();
    forceSnapshotTimeIndex_ = -1;
    if (cyclicPlaneInfo::getCyclicPlaneInfo().size() > 0)
    {
        forAll (immersedBodies_,bodyId)
        {
            if (!immersedBodies_[bodyId].getGeomModel().isCluster())
            {
                vector transVec = vector::zero;

                if (detectCyclicContact(
                    immersedBodies_[bodyId].getWallCntInfo(),
                    transVec
                ))
                {
                    verletList_.removeBodyFromVList(immersedBodies_[bodyId]);

                    scalar thrSurf(readScalar(HFDIBDEMDict_.lookup("surfaceThreshold")));
                    std::shared_ptr<periodicBody> newPeriodicBody
                        = std::make_shared<periodicBody>(mesh_, thrSurf);

                    newPeriodicBody->setRhoS(immersedBodies_[bodyId].getGeomModel().getRhoS());
                    std::shared_ptr<geomModel> iBcopy(immersedBodies_[bodyId].getGeomModel().getCopy());
                    iBcopy->bodyMovePoints(transVec);
                    newPeriodicBody->addBodyToCluster(immersedBodies_[bodyId].getGeomModelPtr());
                    newPeriodicBody->addBodyToCluster(iBcopy);
                    immersedBodies_[bodyId].getGeomModelPtr() = newPeriodicBody;

                    verletList_.addBodyToVList(immersedBodies_[bodyId]);
                    Info << "Periodic body created for body " << bodyId << endl;
                }
            }
            else
            {
                periodicBody& cBody = dynamic_cast<periodicBody&>(immersedBodies_[bodyId].getGeomModel());

                if(cBody.shouldBeUnclustered())
                {
                    verletList_.removeBodyFromVList(immersedBodies_[bodyId]);

                    immersedBodies_[bodyId].getGeomModelPtr() = cBody.getRemGeomModel();

                    verletList_.addBodyToVList(immersedBodies_[bodyId]);
                    Info << "Periodic body unclustered for body " << bodyId << endl;
                }
            }
        }
    }

    scalar deltaTime(mesh_.time().deltaT().value());
    scalar pos(0.0);
    scalar step(stepDEM_);
    // scalar timeStep(step*deltaTime);
    List<DynamicList<pointField>> bodiesPositionList(Pstream::nProcs());
    // Infos <<bodiesPositionList.size() << endl;
    HashTable <label,Tuple2<label, label>,Hash<Tuple2<label, label>>> syncOutForceKeyTable;
    HashTable <label,Tuple2<label, label>,Hash<Tuple2<label, label>>> contactResolvedKeyTable;
    HashTable <label,label,Hash<label>> wallContactIBTable;

    const List<string> movingWallNames
    (
        wallMotionInfo::all().sortedToc()
    );

    forAll(movingWallNames, movingWallI)
    {
        const wallMotionState& motionState =
            wallMotionInfo::state(movingWallNames[movingWallI]);

        if (motionState.timeIndex() != mesh_.time().timeIndex())
        {
            FatalErrorInFunction
                << "Moving DEM wall '" << movingWallNames[movingWallI]
                << "' was not updated for CFD time "
                << mesh_.time().timeName() << "." << nl
                << "Call updateMovingWallsFromMesh() immediately after "
                << "mesh.update() before updateDEM()."
                << exit(FatalError);
        }
    }

    List<vector> movingWallImpulses
    (
        movingWallNames.size(),
        vector::zero
    );

    DynamicList<TccContact> localTccContacts;
    while( pos < 1)
    {
        localTccContacts.clear();
        bodiesPositionList[Pstream::myProcNo()].clear();

        InfoH << DEM_Info << " Start DEM pos: " << pos
            << " DEM step: " << step << endl;

        InfoH << basic_Info << " DEM - CFD Time: "
            << mesh_.time().value() + deltaTime*pos << endl;

        forAll (immersedBodies_,ib)
        {
            immersedBodies_[ib].updateMovement(deltaTime*step*0.5);

            if(Pstream::myProcNo() == 0 )
            {
                immersedBodies_[ib].moveImmersedBody(deltaTime*step);
                if(immersedBodies_[ib].getGeomModel().getcType() != cluster)
                {
                    bodiesPositionList[Pstream::myProcNo()].append(immersedBodies_[ib].getGeomModel().getBodyPoints());
                }
                else
                {
                    clusterBody& cBody = dynamic_cast<clusterBody&>(immersedBodies_[ib].getGeomModel());
                    std::vector<std::shared_ptr<geomModel>>& cBodies = cBody.getClusterBodies();
                    for (auto& cB : cBodies)
                    {
                        bodiesPositionList[Pstream::myProcNo()].append(cB->getBodyPoints());
                    }
                }
            }
        }

        Pstream::gatherList(bodiesPositionList,0);
        Pstream::scatterList(bodiesPositionList,0);

        label bodyIndex(0);
        forAll (immersedBodies_,ib)
        {
            if(immersedBodies_[ib].getGeomModel().getcType() != cluster)
            {
                immersedBodies_[ib].getGeomModel().setBodyPosition(bodiesPositionList[0][bodyIndex++]);
            }
            else
            {
                clusterBody& cBody = dynamic_cast<clusterBody&>(immersedBodies_[ib].getGeomModel());
                std::vector<std::shared_ptr<geomModel>>& cBodies = cBody.getClusterBodies();
                for (auto& cB : cBodies)
                {
                    cB->setBodyPosition(bodiesPositionList[0][bodyIndex++]);
                }
            }
        }

        bodiesPositionList[Pstream::myProcNo()].clear();

        // Particle positions above are at the end of this DEM substep.
        // Evaluate contact against the piston at that same fractional time.
        setMovingWallsAtFraction(pos + step);

        verletList_.update(immersedBodies_);

        DynamicLabelList wallContactIB;
        wallContactIBTable.clear();
        forAll (immersedBodies_,bodyId)
        {
            immersedBody& cIb(immersedBodies_[bodyId]);
            if (cIb.getIsActive())
            {
                // set F_ and T_ to zero.
                cIb.resetContactForces();

                if(cIb.getbodyOperation() != 0)
                {
                    // detect wall contact
                    if(detectWallContact
                    (
                        mesh_,
                        cIb.getibContactClass(),
                        cIb.getWallCntInfo()
                    ))
                    {
                        cIb.getibContactClass().setWallContact(true);

                        if (cIb.getWallCntInfo().hasStaticContactPatch())
                        {
                            cIb.getibContactClass().inContactWithStatic(true);
                        }

                        wallContactIB.append(bodyId);
                        wallContactIBTable.insert(bodyId,wallContactIB.size()-1);
                        // cIb.getWallCntInfo().registerSubContactList(wallContactList);
                    }
                    else
                    {
                        // Broad-phase contact was lost.  Drop the archived
                        // elastic state immediately so a later re-contact
                        // starts with a fresh tangential spring.
                        cIb.getWallCntInfo().clearOldContact();
                    }
                }
            }
        }
        // possibleWallContacts = wallContactIB.size();
        List<bool> wallContactResolvedList(wallContactIB.size(),false);

        if(wallContactIB.size() > 0)
        {
            forAll(wallContactIB, wallContactI)
            {
                immersedBody& cIb(immersedBodies_[wallContactIB[wallContactI]]);

                // Keep a wall contact on the same rank from one DEM substep
                // to the next so its local elastic tangential history remains
                // valid without an additional MPI synchronization.
                const label ownerProc =
                    cIb.getBodyId() % Pstream::nProcs();

                if (Pstream::myProcNo() != ownerProc)
                {
                    continue;
                }

                cIb.getWallCntInfo().findContactAreas();
                cIb.getWallCntInfo().restoreTangentialHistory();

                DynamicList<wallSubContactInfo*> wallContactList;
                cIb.getWallCntInfo().registerSubContactList(wallContactList);
    
                List<bool> wallcRList(wallContactList.size(),false);

                forAll(wallContactList,sC)
                {
                    wallSubContactInfo* sCW = wallContactList[sC];
                    bool resolved(solveWallContact(
                        mesh_,
                        cIb.getWallCntInfo(),
                        deltaTime*step,
                        *sCW
                    ));

                    sCW->setResolvedContact(resolved);
                    if (recordTccLifetimes_ && resolved)
                    {
                        localTccContacts.append(TccContact
                        (
                            Tuple2<label,label>(tccBodyIds_[wallContactIB[wallContactI]], -1),
                            sCW->getNormalForce() + sCW->getTangentialForce()
                        ));
                    }
                    wallContactResolvedList[wallContactI] += resolved;
                    wallcRList[sC] = resolved;

                    if (resolved && sCW->getContactPatches().size() == 1)
                    {
                        const string& wallName =
                            sCW->getContactPatches()[0];

                        if (wallMotionInfo::isMoving(wallName))
                        {
                            forAll(movingWallNames, movingWallI)
                            {
                                if (movingWallNames[movingWallI] == wallName)
                                {
                                    // getOutForce() is the force on the
                                    // particle.  The wall reaction has the
                                    // opposite sign.  Accumulate impulse so
                                    // variable DEM substeps are handled.
                                    movingWallImpulses[movingWallI] -=
                                        sCW->getOutForce().F
                                       *(deltaTime*step);
                                    break;
                                }
                            }
                        }
                    }
                }
            }

            reduce(wallContactResolvedList,sumOp<List<bool>>());

            List<vector> iBodyOutForceList(wallContactIB.size(),vector::zero);
            List<vector> iBodyOutTorqueList(wallContactIB.size(),vector::zero);

            forAll (wallContactIB,iB)
            {
                immersedBody& cIb(immersedBodies_[wallContactIB[iB]]);
                if(wallContactIBTable.found(cIb.getBodyId()))
                {
                    label cKey(wallContactIBTable[cIb.getBodyId()]);
                    if(wallContactResolvedList[cKey])
                    {
                        std::vector<std::shared_ptr<wallSubContactInfo>>& subCList
                            = cIb.getWallCntInfo().getWallSCList();

                        for(auto sCW : subCList)
                        {
                            iBodyOutForceList[cKey] += sCW->getOutForce().F;
                            iBodyOutTorqueList[cKey] += sCW->getOutForce().T;
                        }
                    }
                }
            }
            reduce(iBodyOutForceList,sumOp<List<vector>>());
            reduce(iBodyOutTorqueList,sumOp<List<vector>>());

            forAll (wallContactIB,iB)
            {
                immersedBody& cIb(immersedBodies_[wallContactIB[iB]]);
                forces cF;
                cF.F = iBodyOutForceList[iB];
                cF.T = iBodyOutTorqueList[iB];

                cIb.updateContactForces(cF);
                cIb.getWallCntInfo().clearUnresolvedContacts();
            }
        }

        wallContactIB.clear();

        DynamicList<prtSubContactInfo*> contactList;
        // check only pairs whose bounding boxes are intersected for the contact
        label vListSize(0);
        for (auto it = verletList_.begin(); it != verletList_.end(); ++it)
        {
            const Tuple2<label, label> cPair = Tuple2<label, label>(it->first, it->second);

            label cInd(cPair.first());
            bool cStatic(immersedBodies_[cInd].getbodyOperation() == 0);

            label tInd(cPair.second());
            bool tStatic(immersedBodies_[tInd].getbodyOperation() == 0);

            if((immersedBodies_[cInd].getIsActive() && immersedBodies_[tInd].getIsActive())
                &&
                !(cStatic && tStatic)
            )
            {
                if(cStatic)
                    immersedBodies_[tInd].inContactWithStatic(true);

                if(tStatic)
                    immersedBodies_[cInd].inContactWithStatic(true);

                prtContactInfo& prtcInfo(getPrtcInfo(
                    cPair)
                );

                prtcInfo.clearData();
                getContacts(
                    mesh_,
                    prtcInfo
                );

                // prtcInfo.syncContactList();

                prtcInfo.registerContactList(contactList);
            }
            vListSize++;
        }

        List<bool> contactResolved(contactList.size(),false);
        List<label> contactResolvedcKey(contactList.size(),0);
        List<label> contactResolvedtKey(contactList.size(),0);
        bool syncedData(true);
        reduce(syncedData, orOp<bool>());

        if(contactList.size() > 0 )
        {
            forAll(contactList, contactI)
            {
                prtSubContactInfo* sCI = contactList[contactI];
                const Tuple2<label, label>& cPair = sCI->getCPair();

                // Hash the stable particle pair instead of partitioning the
                // changing flattened contact list.  All subcontacts of a pair
                // remain on one rank, preserving their local Ft histories.
                const unsigned pairHash =
                    Hash<Tuple2<label, label>>()(cPair);

                const label ownerProc =
                    pairHash % unsigned(Pstream::nProcs());

                if (Pstream::myProcNo() != ownerProc)
                {
                    continue;
                }

                contactResolvedcKey[contactI] = cPair.first();
                contactResolvedtKey[contactI] = cPair.second();

                ibContactClass& cClass(immersedBodies_[cPair.first()].getibContactClass());
                ibContactClass& tClass(immersedBodies_[cPair.second()].getibContactClass());

                if(detectPrtPrtContact(mesh_,cClass,tClass,*sCI))
                {
                    // resolvedPrtContacts++;
                    prtContactInfo& prtcInfo(getPrtcInfo(cPair));

                    bool resolved(solvePrtContact(mesh_, prtcInfo, *sCI, deltaTime*step));
                    sCI->setResolvedContact(resolved);
                    if (recordTccLifetimes_ && resolved)
                    {
                        localTccContacts.append(TccContact
                        (
                            Tuple2<label,label>(tccBodyIds_[cPair.first()], tccBodyIds_[cPair.second()]),
                            sCI->getNormalForce() + sCI->getTangentialForce()
                        ));
                    }

                    contactResolved[contactI] += resolved;
                }
            }
        }

        reduce(contactResolved,sumOp<List<bool>>());
        reduce(contactResolvedcKey,sumOp<List<label>>());
        reduce(contactResolvedtKey,sumOp<List<label>>());
        contactResolvedKeyTable.clear();
        forAll(contactResolvedcKey,cKey)
        {
            contactResolvedKeyTable.insert(Tuple2<label, label>(contactResolvedcKey[cKey],contactResolvedtKey[cKey]),cKey);
        }
        List<vector> cBodyOutForceList(vListSize,vector::zero);
        List<vector> cBodyOutTorqueList(vListSize,vector::zero);
        List<vector> tBodyOutForceList(vListSize,vector::zero);
        List<vector> tBodyOutTorqueList(vListSize,vector::zero);
        syncOutForceKeyTable.clear();

        label nIter(0);
        for (auto it = verletList_.begin(); it != verletList_.end(); ++it)
        {
            const Tuple2<label, label> cPair = Tuple2<label, label>(it->first, it->second);

            prtContactInfo& prtcInfo(getPrtcInfo(cPair));

            if(contactResolvedKeyTable.found(cPair))
            {
                label nSubContact(0);
                std::vector<std::shared_ptr<prtSubContactInfo>>& subCList
                    = prtcInfo.getPrtSCList();
                for(auto sC : subCList)
                {
                    nSubContact++;
                    cBodyOutForceList[nIter] += sC->getOutForce().first().F;
                    cBodyOutTorqueList[nIter] += sC->getOutForce().first().T;
                    tBodyOutForceList[nIter] += sC->getOutForce().second().F;
                    tBodyOutTorqueList[nIter] += sC->getOutForce().second().T;
                }
            }
            syncOutForceKeyTable.insert(cPair,nIter);
            nIter++;
        }

        reduce(cBodyOutForceList,sumOp<List<vector>>());
        reduce(cBodyOutTorqueList,sumOp<List<vector>>());
        reduce(tBodyOutForceList,sumOp<List<vector>>());
        reduce(tBodyOutTorqueList,sumOp<List<vector>>());

        label nvListIter(0);

        for (auto it = verletList_.begin(); it != verletList_.end(); ++it)
        {
            const Tuple2<label, label> cPair = Tuple2<label, label>(it->first, it->second);
            label cInd(cPair.first());
            label tInd(cPair.second());

            if(!contactResolvedKeyTable.found(cPair))
            {
                if(prtcInfoTable_.found(cPair))
                {
                    prtcInfoTable_.erase(cPair);
                    continue;
                }
            }
            else if(contactResolved[contactResolvedKeyTable[cPair]])
            {
                if(!syncOutForceKeyTable.found(cPair))
                {
                    Pout <<" -- cPair  "<<cInd << " - "<<tInd << " not found in syncOutForceKeyTable" << endl;
                    continue;
                }

                nvListIter = syncOutForceKeyTable[cPair];
                if(nvListIter > cBodyOutForceList.size())
                {
                    Pout <<" -- cPair  "<<cInd << " - "<<tInd << " nvListIter > bodiesOutForceList[Pstream::myProcNo()].size()" << endl;
                    continue;
                }

                vector F1 = vector::zero;
                vector T1 = vector::zero;
                vector F2 = vector::zero;
                vector T2 = vector::zero;

                F1 += cBodyOutForceList[nvListIter];
                T1 += cBodyOutTorqueList[nvListIter];
                F2 += tBodyOutForceList[nvListIter];
                T2 += tBodyOutTorqueList[nvListIter];

                forces cF;
                cF.F = F1;
                cF.T = T1;
                forces tF;
                tF.F = F2;
                tF.T = T2;

                immersedBodies_[cInd].updateContactForces(cF);
                immersedBodies_[tInd].updateContactForces(tF);
            }
            else
            {
                if(prtcInfoTable_.found(cPair))
                {
                    prtcInfoTable_.erase(cPair);
                    continue;
                }
            }
        }

        forAll (immersedBodies_,ib)
        {
            immersedBodies_[ib].updateMovement(deltaTime*step*0.5);
            immersedBodies_[ib].printBodyInfo();
            // immersedBodies_[ib].computeBodyCoNumber();
            // if (maxCoNum < immersedBodies_[ib].getCoNum())
            // {
                // maxCoNum = immersedBodies_[ib].getCoNum();
                // bodyId = ib;
            // }
        }
        // InfoH << basic_Info << "Max CoNum = " << maxCoNum << " at body " << bodyId << endl;

        pos += step;
        if (recordTccLifetimes_)
        {
            const double sampleTime = mesh_.time().value() - (1.0 - pos)*deltaTime;
            observeSolvedTcc(sampleTime, localTccContacts);
        }

        if (pos + step + SMALL >= 1)
            step = 1 - pos;
//OS Time effitiency Testing
        // demItegrationTime_ = DEMIntergrationRun.timeIncrement();
//OS Time effitiency Testing
    }

    if (recordTccLifetimes_ && Pstream::master())
    {
        try
        {
            tccAnalysis_->events.flush();
            tccAnalysis_->exits.flush();
        }
        catch (const std::exception& e)
        {
            FatalErrorInFunction << "Flushing TCC lifetime events: " << e.what()
                << exit(FatalError);
        }
    }

    setMovingWallsAtFraction(1.0);
    forceSnapshotTimeIndex_ = mesh_.time().timeIndex();

    if (movingWallNames.size() > 0)
    {
        reduce(movingWallImpulses, sumOp<List<vector>>());
        writeMovingWallDEMForces
        (
            movingWallNames,
            movingWallImpulses,
            deltaTime
        );
    }
}
//---------------------------------------------------------------------------//
prtContactInfo& openHFDIBDEM::getPrtcInfo(Tuple2<label,label> cPair)
{
    if(!prtcInfoTable_.found(cPair))
    {
        prtcInfoTable_.insert(cPair, autoPtr<prtContactInfo>( new prtContactInfo(
            immersedBodies_[cPair.first()].getibContactClass(),
            immersedBodies_[cPair.first()].getContactVars(),
            immersedBodies_[cPair.second()].getibContactClass(),
            immersedBodies_[cPair.second()].getContactVars()
        )));
    }

    return prtcInfoTable_[cPair]();
}
//---------------------------------------------------------------------------//
// function to either add or remove bodies from the simulation
void openHFDIBDEM::addRemoveBodies
(
    volScalarField& body,
    volVectorField& U,
    volScalarField& refineF
)
{
    forAll (addModels_,modelI)
    {
        word bodyName(bodyNames_[modelI]);

        label maxAdditions(50);
        label cAddition(0);

        while (addModels_[modelI].shouldAddBody(body) and cAddition < maxAdditions)
        {
            InfoH << addModel_Info << "addModel invoked action, trying to add new body" << endl;
            std::shared_ptr<geomModel> bodyGeomModel(addModels_[modelI].addBody(body, immersedBodies_));

            cAddition++;

            if (addModels_[modelI].getBodyAdded())
            {
                InfoH << addModel_Info << "STL file correctly generated, registering the new body" << endl;

                // prepare pointer list for IBs (increase its size)
                label newIBSize(immersedBodies_.size()+1);
                label addIBPos(newIBSize - 1);
                immersedBodies_.setSize(newIBSize);

                // create the new body
                immersedBodies_.set
                (
                    addIBPos,
                    new immersedBody
                    (
                        bodyName,
                        mesh_,
                        HFDIBDEMDict_,
                        transportProperties_,
                        addIBPos,
                        recomputeM0_,
                        bodyGeomModel,
                        ibInterp_,
                        cellPoints_
                    )
                );

                // get reference for further processing
                immersedBody& nBody(immersedBodies_[addIBPos]);
                nBody.createImmersedBody(body,refineF);
                nBody.computeBodyCharPars();
                if (nBody.getStartSynced())
                {
                    nBody.initSyncWithFlow(U);
                }
                verletList_.addBodyToVList(nBody);

                InfoH << addModel_Info
                    << "new body included into the simulation" << endl;
                cAddition = 0;
            }
            else
            {
                InfoH << addModel_Info
                    << "new body should have been added but was not "
                    << "(probably overlap with an existing body)"
                    << endl;
            }
        }
    }
    assignTccBodyIds();
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::updateFSCoupling
(
    volScalarField& body,
    volVectorField& f
)
{
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            immersedBodies_[bodyId].pimpleUpdate(body,f);
        }
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::restartSimulation
(
    volScalarField& body,
    volScalarField& refineF,
    word runTime
)
{
    word timePath(recordOutDir_+"/"+runTime);
    fileNameList files(readDir(timePath));
    scalar thrSurf(readScalar(HFDIBDEMDict_.lookup("surfaceThreshold")));

    std::set<label> restoredTccIds;
    if (recordTccLifetimes_) Foam::sort(files);
    forAll(files,f)
    {
        IOdictionary bodyDict
        (
            IOobject
            (
                timePath + "/" + files[f],
                mesh_,
                IOobject::MUST_READ,
                IOobject::NO_WRITE
            )
        );

        const label snapshotId = readLabel(bodyDict.lookup("bodyId"));
        word bodyId(std::to_string(snapshotId));
        if (recordTccLifetimes_)
        {
            const bool stored = bodyDict.found("tccBodyId");
            if (stored != tccRestored_)
            {
                FatalIOErrorInFunction(bodyDict)
                    << "TCC identity metadata and checkpoint do not match for "
                    << files[f] << exit(FatalIOError);
            }
            const label id = stored ? readLabel(bodyDict.lookup("tccBodyId")) : snapshotId;
            if (id < 0 || (stored && id > lastTccBodyId_) || !restoredTccIds.insert(id).second)
            {
                FatalIOErrorInFunction(bodyDict) << "Invalid or duplicate TCC body ID "
                    << id << exit(FatalIOError);
            }
            tccBodyIds_.push_back(id);
            lastTccBodyId_ = Foam::max(lastTccBodyId_, id);
        }
        word bodyName(bodyDict.lookup("bodyName"));
        vector Vel(bodyDict.lookup("Vel"));
        scalar omega(readScalar(bodyDict.lookup("omega")));
        vector Axis(bodyDict.lookup("Axis"));
        bool isStatic(readBool(bodyDict.lookup("static")));
        label timeStepsInContWStatic(readLabel(bodyDict.lookup("timeStepsInContWStatic")));

        std::shared_ptr<geomModel> bodyGeomModel;
        word bodyGeom;
        // check if the immersedDict_ contains bodyGeom
        if (HFDIBDEMDict_.subDict(bodyName).found("bodyGeom"))
        {
            word input = HFDIBDEMDict_.subDict(bodyName).lookup("bodyGeom");
            bodyGeom = input;
            InfoH << iB_Info << "Found bodyGeom for "
                << bodyName << ", the body is: " << bodyGeom << endl;
        }
        else
        {
            bodyGeom = "convex";
            InfoH << iB_Info << "Did not find bodyGeom for "
                << bodyName << ", using bodyGeom: " << bodyGeom << endl;
        }

        if(bodyGeom == "convex")
        {
            word stlPath(timePath + "/stlFiles/"+bodyId+".stl");
            bodyGeomModel = std::make_shared<convexBody>(mesh_,stlPath,thrSurf);
        }
        else if(bodyGeom == "nonConvex")
        {
            word stlPath(timePath + "/stlFiles/"+bodyId+".stl");
            bodyGeomModel = std::make_shared<nonConvexBody>(mesh_,stlPath,thrSurf);
        }
        else if(bodyGeom == "sphere")
        {
            vector startPosition = bodyDict.subDict("sphere").lookup("position");
            scalar radius = readScalar(bodyDict.subDict("sphere").lookup("radius"));

            bodyGeomModel = std::make_shared<sphereBody>(mesh_,startPosition,radius,thrSurf);
        }
        else
        {
            word stlPath(timePath + "/stlFiles/"+bodyId+".stl");
            InfoH << iB_Info << "bodyGeom: " << bodyGeom
                << " not supported, using bodyGeom nonConvex" << endl;
            bodyGeom = "nonConvex";
            bodyGeomModel = std::make_shared<nonConvexBody>(mesh_,stlPath,thrSurf);
        }

        label newIBSize(immersedBodies_.size()+1);
        label addIBPos(newIBSize - 1);
        immersedBodies_.setSize(newIBSize);

        InfoH << iB_Info << "Restarting body: " << bodyId << " as "
            << addIBPos << " bodyName: " << bodyName << endl;
        immersedBodies_.set
        (
            addIBPos,
            new immersedBody
            (
                bodyName,
                mesh_,
                HFDIBDEMDict_,
                transportProperties_,
                addIBPos,
                recomputeM0_,
                bodyGeomModel,
                ibInterp_,
                cellPoints_
            )
        );

        immersedBodies_[addIBPos].createImmersedBody(body,refineF);
        immersedBodies_[addIBPos].computeBodyCharPars();
        immersedBodies_[addIBPos].setRestartSim(Vel,omega,Axis,isStatic,timeStepsInContWStatic);
        verletList_.addBodyToVList(immersedBodies_[addIBPos]);
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::preCalculateCellPoints()
{
    cellPoints_.clear();
    cellPoints_.setSize(mesh_.nCells());
    forAll(mesh_.C(), cellI)
    {
        cellPoints_[cellI] = mesh_.cellPoints()[cellI];
    }

    forAll (immersedBodies_,bodyId)
    {
        immersedBodies_[bodyId].getGeomModel().resetHashTable();
    }
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::writeFirtsTimeBodiesInfo()
{
    observeInitialTcc();
    word curOutDir(recordOutDir_ + "/" + mesh_.time().timeName());
    bool checkExistance(false);
    if(!recordSimulation_ || isDir(curOutDir))
        return;
    reduce(checkExistance,orOp<bool>());
    if(Pstream::myProcNo() == 0)
    {
        mkDir(curOutDir);
        mkDir(curOutDir +"/stlFiles");
    }
    reduce(checkExistance,orOp<bool>());

    DynamicLabelList activeIB;
    forAll (immersedBodies_,bodyId)
    {
        if (immersedBodies_[bodyId].getIsActive())
        {
            activeIB.append(bodyId);
        }
    }

    wordList bodyNames;
    scalar listZize(activeIB.size());
    label bodiesPerProc = ceil(listZize/Pstream::nProcs());
    InfoH << basic_Info << "Active IB listZize      : " << listZize<< endl;
    InfoH << basic_Info << "bodiesPerProc : " << bodiesPerProc<< endl;

    for(int assignProc = Pstream::myProcNo()*bodiesPerProc; assignProc < min((Pstream::myProcNo()+1)*bodiesPerProc,activeIB.size()); assignProc++)
    {
        const label bodyId(activeIB[assignProc]);
        word path(curOutDir + "/body" + std::to_string(immersedBodies_[bodyId].getBodyId()) +".info");
        OFstream ofStream(path);
        IOobject outClass
            (
                path,
                mesh_,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            );
        IOdictionary outDict(outClass);

        outDict.writeHeader(ofStream);
        immersedBodies_[bodyId].recordBodyInfo(outDict,curOutDir);
        if (recordTccLifetimes_)
        {
            outDict.set("tccBodyId", tccBodyIds_[bodyId]);
        }
        outDict.writeData(ofStream);
    }

    writeTcc(curOutDir);
}
//---------------------------------------------------------------------------//
void openHFDIBDEM::setSolverInfo()
{
    solverInfo::setOnlyDEM(true);
}
//---------------------------------------------------------------------------//
