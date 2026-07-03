#include "FillOrigami.hpp"

#include "../ClipperUtils.hpp"
#include "../Surface.hpp"
#include "../ExPolygon.hpp"
#include "../Polyline.hpp"
#include "../libslic3r.h"

#include <vector>
#include <array>
#include <map>
#include <set>
#include <deque>
#include <cmath>
#include <algorithm>
#include <utility>

namespace Slic3r {

namespace {

// ---------------------------------------------------------------------------
// C++ port of atrail.py (the checkerboard A-trail) + clip.py (the RQ3
// boundary-tracing clip and parity patch), from the origami-toolpath-thesis.
//
// Everything here is in millimetres (double). The pipeline per region is:
//   1. build a padded Miura crease graph over the region bbox;
//   2. clip it to the outline: split creases at outline crossings, keep the
//      inside sub-segments, and build a border cycle through {outline vertices}
//      U {crossings} in perimeter order (clip.py);
//   3. patch parity: pair the odd-degree crease-ends along the border arc, which
//      makes the printed graph Eulerian without crossing the interior (RQ3);
//   4. 2-colour faces, build G_B, take a spanning forest, derive the transition
//      system, and trace the A-trail -> one continuous crossing-free stroke per
//      connected region (atrail.py).
// ---------------------------------------------------------------------------

constexpr char CREASE = 'C';   // printed crease (M/V/U collapsed)
constexpr char BORDER = 'B';   // border-cycle edge (adjacency only, not printed)

struct ATrail {
    std::vector<double>            X, Y;     // vertex coords (mm)
    std::vector<std::array<int,2>> E;        // edges
    std::vector<char>              A;        // per-edge: CREASE or BORDER
    std::vector<std::vector<int>>  vinc;     // incident CREASE (printed) edges per vertex
    std::vector<std::vector<int>>  badj;     // BORDER neighbours per vertex

    int nv() const { return int(X.size()); }
    int other(int e, int v) const { return E[e][0] == v ? E[e][1] : E[e][0]; }

    void rebuild_incidence() {
        vinc.assign(nv(), {});
        badj.assign(nv(), {});
        for (int e = 0; e < int(E.size()); ++e) {
            int a = E[e][0], b = E[e][1];
            if (A[e] == BORDER) { badj[a].push_back(b); badj[b].push_back(a); }
            else                { vinc[a].push_back(e); vinc[b].push_back(e); }
        }
    }

    std::vector<int> rotation(int v) const {
        std::vector<int> r = vinc[v];
        const double x0 = X[v], y0 = Y[v];
        std::sort(r.begin(), r.end(), [&](int e1, int e2){
            int a = other(e1, v), b = other(e2, v);
            return std::atan2(Y[a]-y0, X[a]-x0) < std::atan2(Y[b]-y0, X[b]-x0);
        });
        return r;
    }

    void add_printed(int a, int b) {
        int e = int(E.size());
        E.push_back({a, b}); A.push_back(CREASE);
        vinc[a].push_back(e); vinc[b].push_back(e);
    }

    // RQ3 boundary patch: walk EACH border component (outer outline + each hole)
    // and pair its odd crease-ends ALONG that loop's arc (boundary segments never
    // cross the interior). One unpaired odd per loop can occur when a crease enters
    // via one loop and leaves via another; those cross-loop leftovers (even in
    // number, by the handshake lemma) are paired last with direct chords.
    void patch_boundary() {
        std::vector<char> visited(nv(), 0);
        std::vector<int> leftovers;
        for (int s = 0; s < nv(); ++s) {
            if (badj[s].empty() || visited[s]) continue;
            std::vector<int> order;
            int prev = -1, cur = s;
            while (cur >= 0 && !visited[cur]) {
                order.push_back(cur); visited[cur] = 1;
                int nxt = -1;
                for (int w : badj[cur]) if (w != prev && !visited[w]) { nxt = w; break; }
                prev = cur; cur = nxt;
            }
            std::vector<int> odd_pos;
            for (int i = 0; i < int(order.size()); ++i)
                if (vinc[order[i]].size() % 2) odd_pos.push_back(i);
            size_t k = 0;
            for (; k + 1 < odd_pos.size(); k += 2)
                for (int j = odd_pos[k]; j < odd_pos[k+1]; ++j)
                    add_printed(order[j], order[j+1]);
            if (odd_pos.size() % 2) leftovers.push_back(order[odd_pos.back()]);
        }
        for (size_t k = 0; k + 1 < leftovers.size(); k += 2)
            add_printed(leftovers[k], leftovers[k+1]);
    }
};

using Dart = std::pair<int,int>;   // (v, e)

// --- combinatorial map: faces from the rotation system (printed edges only) ---
int trace_faces(const ATrail &g,
                const std::vector<std::vector<int>> &rot,
                const std::vector<std::map<int,int>> &rotidx,
                std::map<Dart,int> &dart_face)
{
    auto nxt = [&](const Dart &d) -> Dart {
        int v = d.first, e = d.second;
        int w = g.other(e, v);
        const std::vector<int> &rw = rot[w];
        int i = rotidx[w].at(e);
        int dgr = int(rw.size());
        return Dart(w, rw[(i - 1 + dgr) % dgr]);
    };
    std::set<Dart> seen;
    int nfaces = 0;
    for (int e = 0; e < int(g.E.size()); ++e) {
        if (g.A[e] != CREASE) continue;
        for (int ep = 0; ep < 2; ++ep) {
            Dart d(g.E[e][ep], e);
            if (seen.count(d)) continue;
            int fid = nfaces++;
            Dart cur = d;
            while (!seen.count(cur)) { seen.insert(cur); dart_face[cur] = fid; cur = nxt(cur); }
        }
    }
    return nfaces;
}

std::vector<int> two_color(const ATrail &g, int nfaces, const std::map<Dart,int> &dart_face)
{
    std::vector<std::set<int>> adj(nfaces);
    for (int e = 0; e < int(g.E.size()); ++e) {
        if (g.A[e] != CREASE) continue;
        int f1 = dart_face.at(Dart(g.E[e][0], e)), f2 = dart_face.at(Dart(g.E[e][1], e));
        if (f1 != f2) { adj[f1].insert(f2); adj[f2].insert(f1); }
    }
    std::vector<int> color(nfaces, -1);
    for (int s = 0; s < nfaces; ++s) {
        if (color[s] != -1) continue;
        color[s] = 0;
        std::deque<int> q{ s };
        while (!q.empty()) {
            int u = q.front(); q.pop_front();
            for (int w : adj[u]) if (color[w] == -1) { color[w] = 1 - color[u]; q.push_back(w); }
        }
    }
    return color;
}

inline std::pair<int,int> fkey(int a, int b) { return a < b ? std::make_pair(a,b) : std::make_pair(b,a); }

// Run the full A-trail trace on a clipped+patched graph; return vertex-index paths.
std::vector<std::vector<int>> trace_atrail(ATrail &g)
{
    g.patch_boundary();

    const int NV = g.nv();
    std::vector<std::vector<int>> rot(NV);
    std::vector<std::map<int,int>> rotidx(NV);
    for (int v = 0; v < NV; ++v) {
        if (g.vinc[v].empty()) continue;
        if (g.vinc[v].size() % 2) return {};         // odd degree remains -> bail (caller falls back)
        rot[v] = g.rotation(v);
        for (int k = 0; k < int(rot[v].size()); ++k) rotidx[v][rot[v][k]] = k;
    }

    std::map<Dart,int> dart_face;
    int nfaces = trace_faces(g, rot, rotidx, dart_face);
    std::vector<int> color = two_color(g, nfaces, dart_face);

    std::map<int, std::set<int>> gb;
    std::map<std::pair<int,int>, int> gb_vertex;
    for (int v = 0; v < NV; ++v) {
        if (rot[v].size() != 4) continue;
        int blacks[4]; int nb = 0;
        for (int k = 0; k < 4; ++k) {
            int f = dart_face.at(Dart(v, rot[v][k]));
            if (color[f] == 0) blacks[nb++] = f;
        }
        std::set<int> bset(blacks, blacks + nb);
        if (bset.size() == 2) {
            auto it = bset.begin(); int a = *it; ++it; int b = *it;
            gb[a].insert(b); gb[b].insert(a);
            gb_vertex[fkey(a, b)] = v;
        }
    }

    std::set<std::pair<int,int>> tree;
    std::set<int> seen;
    for (const auto &kv : gb) {
        if (seen.count(kv.first)) continue;
        seen.insert(kv.first);
        std::deque<int> q{ kv.first };
        while (!q.empty()) {
            int u = q.front(); q.pop_front();
            for (int w : gb[u]) if (!seen.count(w)) { seen.insert(w); tree.insert(fkey(u,w)); q.push_back(w); }
        }
    }
    std::set<int> merge_v;
    for (const auto &te : tree) { auto it = gb_vertex.find(te); if (it != gb_vertex.end()) merge_v.insert(it->second); }

    std::vector<std::map<int,int>> partner(NV);
    auto set_pair = [&](int v, int ea, int eb){ partner[v][ea] = eb; partner[v][eb] = ea; };
    for (int v = 0; v < NV; ++v) {
        const std::vector<int> &r = rot[v];
        const int d = int(r.size());
        if (d == 2) { set_pair(v, r[0], r[1]); continue; }
        if (d != 4) continue;
        bool black_k[4];
        for (int k = 0; k < 4; ++k) black_k[k] = (color[dart_face.at(Dart(v, r[k]))] == 0);
        const bool merge = merge_v.count(v) != 0;     // merge => round WHITE corners
        for (int k = 0; k < 4; ++k)
            if (merge ? !black_k[k] : black_k[k]) set_pair(v, r[k], r[(k + 1) % 4]);
    }

    std::vector<std::vector<int>> paths;
    std::set<int> used;
    for (int start = 0; start < int(g.E.size()); ++start) {
        if (g.A[start] != CREASE || used.count(start)) continue;
        int e = start, v = g.E[e][1];
        std::vector<int> verts{ g.E[e][0] };
        bool ok = true;
        while (!used.count(e)) {
            used.insert(e);
            verts.push_back(v);
            auto pit = partner[v].find(e);
            if (pit == partner[v].end()) { ok = false; break; }
            int out = pit->second;
            v = g.other(out, v); e = out;
        }
        if (ok && verts.size() >= 2) paths.push_back(std::move(verts));
    }
    return paths;
}

// --- clip.py geometry ------------------------------------------------------
bool point_in_polygon(double x, double y, const std::vector<std::array<double,2>> &poly) {
    bool inside = false;
    int n = int(poly.size());
    for (int i = 0; i < n; ++i) {
        double x1 = poly[i][0], y1 = poly[i][1];
        double x2 = poly[(i+1)%n][0], y2 = poly[(i+1)%n][1];
        if ((y1 > y) != (y2 > y) && x < x1 + (y - y1) * (x2 - x1) / (y2 - y1)) inside = !inside;
    }
    return inside;
}

// segment a->b vs c->d; return true + (t, px, py) on a->b
bool seg_intersect(double ax, double ay, double bx, double by,
                   double cx, double cy, double dx, double dy,
                   double &t, double &px, double &py) {
    double rx = bx-ax, ry = by-ay, sx = dx-cx, sy = dy-cy;
    double rxs = rx*sy - ry*sx;
    if (std::abs(rxs) < 1e-12) return false;
    double qpx = cx-ax, qpy = cy-ay;
    t = (qpx*sy - qpy*sx) / rxs;
    double u = (qpx*ry - qpy*rx) / rxs;
    if (t >= -1e-9 && t <= 1+1e-9 && u >= -1e-9 && u <= 1+1e-9) { px = ax+t*rx; py = ay+t*ry; return true; }
    return false;
}

// Build the clipped+border graph from a Miura (mc*) and a region given as boundary
// loops in mm: loops[0] = outer (CCW), loops[1..] = holes. Creases are kept inside
// the outer loop and outside every hole; each loop becomes its own Border cycle.
ATrail build_clipped(const std::vector<double> &mcx, const std::vector<double> &mcy,
                     const std::vector<std::array<int,2>> &medges,
                     const std::vector<std::vector<std::array<double,2>>> &loopsIn)
{
    // tiny deterministic off-lattice perturbation per loop (avoids degeneracies)
    std::vector<std::vector<std::array<double,2>>> loops;
    for (const auto &lp : loopsIn) {
        std::vector<std::array<double,2>> q;
        q.reserve(lp.size());
        for (auto &p : lp) q.push_back({ p[0] + 9.1e-4, p[1] + 5.3e-4 });
        loops.push_back(std::move(q));
    }
    auto in_region = [&](double x, double y){
        if (!point_in_polygon(x, y, loops[0])) return false;
        for (size_t h = 1; h < loops.size(); ++h)
            if (point_in_polygon(x, y, loops[h])) return false;
        return true;
    };

    ATrail g;
    g.X = mcx; g.Y = mcy;                            // miura vertices keep ids 0..NM-1
    std::vector<char> inside(mcx.size());
    for (int v = 0; v < int(mcx.size()); ++v) inside[v] = in_region(mcx[v], mcy[v]) ? 1 : 0;

    struct B { int loop; double perim; int vid; };
    std::vector<B> boundary;
    for (size_t li = 0; li < loops.size(); ++li)     // loop vertices are boundary vertices
        for (int i = 0; i < int(loops[li].size()); ++i) {
            int id = int(g.X.size());
            g.X.push_back(loops[li][i][0]); g.Y.push_back(loops[li][i][1]);
            boundary.push_back({ int(li), double(i), id });
        }

    for (auto &ev : medges) {
        int u = ev[0], v = ev[1];
        struct Cx { double t, px, py, perim; int loop; };
        std::vector<Cx> cs;
        for (size_t li = 0; li < loops.size(); ++li) {
            int n = int(loops[li].size());
            for (int i = 0; i < n; ++i) {
                double t, px, py;
                if (seg_intersect(mcx[u], mcy[u], mcx[v], mcy[v],
                                  loops[li][i][0], loops[li][i][1],
                                  loops[li][(i+1)%n][0], loops[li][(i+1)%n][1], t, px, py)) {
                    double ex = loops[li][i][0], ey = loops[li][i][1];
                    double fx = loops[li][(i+1)%n][0], fy = loops[li][(i+1)%n][1];
                    double fl = std::hypot(px-ex, py-ey) / std::max(1e-12, std::hypot(fx-ex, fy-ey));
                    cs.push_back({ t, px, py, double(i) + fl, int(li) });
                }
            }
        }
        std::sort(cs.begin(), cs.end(), [](const Cx&a, const Cx&b){ return a.t < b.t; });
        std::vector<Cx> ded;
        for (auto &c : cs) if (ded.empty() || std::abs(c.t - ded.back().t) > 1e-9) ded.push_back(c);

        if (ded.empty()) {
            if (inside[u] && inside[v]) { g.E.push_back({u, v}); g.A.push_back(CREASE); }
            continue;
        }
        std::vector<int> bp_id;
        bp_id.push_back(u);
        for (auto &c : ded) {
            int id = int(g.X.size());
            g.X.push_back(c.px); g.Y.push_back(c.py);
            boundary.push_back({ c.loop, c.perim, id });
            bp_id.push_back(id);
        }
        bp_id.push_back(v);
        bool cur = inside[u] != 0;
        int last = int(bp_id.size()) - 2;
        for (int k = 0; k < int(bp_id.size()) - 1; ++k) {
            if (cur && (k == 0 || k == last)) { g.E.push_back({bp_id[k], bp_id[k+1]}); g.A.push_back(CREASE); }
            cur = !cur;
        }
    }

    // one Border cycle per loop, in that loop's perimeter order
    std::sort(boundary.begin(), boundary.end(), [](const B&a, const B&b){
        if (a.loop != b.loop) return a.loop < b.loop;
        if (a.perim != b.perim) return a.perim < b.perim;
        return a.vid < b.vid; });
    size_t i = 0;
    while (i < boundary.size()) {
        size_t j = i;
        while (j < boundary.size() && boundary[j].loop == boundary[i].loop) ++j;
        int m = int(j - i);
        for (int k = 0; k < m; ++k) {
            g.E.push_back({ boundary[i + k].vid, boundary[i + (k+1) % m].vid });
            g.A.push_back(BORDER);
        }
        i = j;
    }

    g.rebuild_incidence();
    return g;
}

} // anonymous namespace

void FillOrigami::_fill_surface_single(const FillParams              &params,
                                       unsigned int                   /*thickness_layers*/,
                                       const std::pair<float, Point> &/*direction*/,
                                       ExPolygon                      expolygon,
                                       Polylines                     &polylines_out)
{
    BoundingBox bb = expolygon.contour.bounding_box();
    const double x0 = unscale<double>(bb.min.x());
    const double y0 = unscale<double>(bb.min.y());
    const double x1 = unscale<double>(bb.max.x());
    const double y1 = unscale<double>(bb.max.y());
    if (x1 - x0 < EPSILON || y1 - y0 < EPSILON) return;

    const double density = std::min(1.0, std::max(0.01, double(params.density)));
    const double cell    = std::max(0.4, this->spacing / density);
    const double shear   = 0.36 * cell;
    const double mg      = 3.0 * cell;

    // --- per-layer infill-angle rotation -----------------------------------
    // Work in a "pattern frame" rotated by theta about the region centre so the
    // Miura is generated axis-aligned, then rotate the toolpath back to world on
    // emit. theta = configured fill angle + 90 deg on odd layers, so consecutive
    // layers cross-hatch. (Swap the 90 deg for a 3-/4-step cycle if preferred.)
    static const double PI_ = 3.14159265358979323846;
    const double theta = double(this->angle) + ((this->layer_id % 2) ? PI_ / 2.0 : 0.0);
    const double cxw = 0.5 * (x0 + x1), cyw = 0.5 * (y0 + y1);
    const double ct = std::cos(theta), st = std::sin(theta);
    auto to_pat = [&](double X, double Y, double &ox, double &oy){       // rotate by -theta
        double dx = X - cxw, dy = Y - cyw; ox = cxw + ct*dx + st*dy; oy = cyw - st*dx + ct*dy; };
    auto emit_pt = [&](double X, double Y){                             // pattern -> world (+theta) -> scaled
        double dx = X - cxw, dy = Y - cyw;
        return Point::new_scale(cxw + ct*dx - st*dy, cyw + st*dx + ct*dy); };

    // --- region loops in the pattern frame (loops[0]=outer, [1..]=holes) ---
    std::vector<std::vector<std::array<double,2>>> loops;
    double pxmin = 1e30, pymin = 1e30, pxmax = -1e30, pymax = -1e30;
    {
        std::vector<std::array<double,2>> outer;
        outer.reserve(expolygon.contour.points.size());
        for (const Point &p : expolygon.contour.points) {
            double ox, oy; to_pat(unscale<double>(p.x()), unscale<double>(p.y()), ox, oy);
            outer.push_back({ ox, oy });
            pxmin = std::min(pxmin, ox); pymin = std::min(pymin, oy);
            pxmax = std::max(pxmax, ox); pymax = std::max(pymax, oy);
        }
        loops.push_back(std::move(outer));
        for (const Polygon &hole : expolygon.holes) {
            std::vector<std::array<double,2>> h;
            h.reserve(hole.points.size());
            for (const Point &p : hole.points) {
                double ox, oy; to_pat(unscale<double>(p.x()), unscale<double>(p.y()), ox, oy);
                h.push_back({ ox, oy });
            }
            loops.push_back(std::move(h));
        }
    }

    // --- build a padded Miura over the pattern-frame bbox ---
    const double X0 = pxmin - mg, Y0 = pymin - mg, X1 = pxmax + mg, Y1 = pymax + mg;
    int nx = std::max(2, int(std::lround((X1 - X0) / cell)));
    int ny = std::max(2, int(std::lround((Y1 - Y0) / cell)));
    std::vector<double> mcx, mcy;
    std::vector<std::array<int,2>> medges;
    mcx.reserve((nx+1)*(ny+1)); mcy.reserve((nx+1)*(ny+1));
    std::vector<std::vector<int>> id(nx+1, std::vector<int>(ny+1));
    for (int i = 0; i <= nx; ++i)
        for (int j = 0; j <= ny; ++j) {
            id[i][j] = int(mcx.size());
            mcx.push_back(X0 + i*cell);
            mcy.push_back(Y0 + j*cell + (i % 2) * shear);
        }
    for (int i = 0; i <= nx; ++i)
        for (int j = 0; j <= ny; ++j) {
            if (i < nx) medges.push_back({ id[i][j], id[i+1][j] });
            if (j < ny) medges.push_back({ id[i][j], id[i][j+1] });
        }

    // --- clip the graph to the region (outer + holes), patch parity, trace ---
    ATrail g = build_clipped(mcx, mcy, medges, loops);
    std::vector<std::vector<int>> paths = trace_atrail(g);

    Polylines result;
    for (auto &verts : paths) {
        Polyline pl;
        pl.points.reserve(verts.size() + 1);
        for (int vi : verts) pl.points.push_back(emit_pt(g.X[vi], g.Y[vi]));
        pl.points.push_back(emit_pt(g.X[verts.front()], g.Y[verts.front()])); // close
        result.emplace_back(std::move(pl));
    }

    // Safety net: if the trace degenerated (e.g. a pathological outline), fall back
    // to clipped crease segments so the region never ends up with empty infill.
    if (result.empty()) {
        Polylines segs;
        segs.reserve(medges.size());
        for (auto &ev : medges) {
            Polyline pl;
            pl.points.push_back(emit_pt(mcx[ev[0]], mcy[ev[0]]));
            pl.points.push_back(emit_pt(mcx[ev[1]], mcy[ev[1]]));
            segs.emplace_back(std::move(pl));
        }
        result = intersection_pl(segs, expolygon);
    }

    for (Polyline &pl : result)
        if (pl.points.size() >= 2) polylines_out.emplace_back(std::move(pl));
}

} // namespace Slic3r
