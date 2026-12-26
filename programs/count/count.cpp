// Third program: counts the loops from the definition, with decimals, among all segments up to a given length.
// It shares no code with the other two. It proves nothing about longer segments.
// usage: count cube|octa|icosa|dodeca|box:H|box3:A:B:C LENGTH
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;
typedef array<double, 3> V3;
typedef array<double, 2> V2;
const double PI = acos(-1.0), E = 1e-9;
V3 sub(V3 a, V3 b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
double dot(V3 a, V3 b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V3 crs(V3 a, V3 b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
double len(V3 a) { return sqrt(dot(a, a)); }
double cr(V2 a, V2 b) { return a[0] * b[1] - a[1] * b[0]; }
vector<V3> P;
vector<vector<int>> F;
vector<vector<V2>> loc;
vector<array<V3, 3>> frame;
map<pair<int, int>, pair<int, int>> edge;  // (p,q) -> face where q follows p, place of p
vector<double> total;
map<pair<int, int>, double> startAng;  // (corner, face) -> angle where the face begins
struct Chord {
  int f;
  V2 a, b;
};
struct Seg {
  int u, w;
  double au, aw, L;
  vector<Chord> c;
};
vector<Seg> seg;
map<vector<long>, int> ids;
double MAX;
long selfcross = 0;
V3 up(int f, V2 x) {
  V3 r = frame[f][0];
  for (int t = 0; t < 3; t++) r[t] += x[0] * frame[f][1][t] + x[1] * frame[f][2][t];
  return r;
}
vector<long> key(const vector<Chord>& c, const array<V3, 3>* M = nullptr) {
  vector<array<long, 3>> k;
  for (auto& h : c) {
    for (V2 e : {h.a, h.b}) {
      V3 m = up(h.f, e);
      if (M) {
        V3 z;
        for (int t = 0; t < 3; t++) z[t] = dot((*M)[t], m);
        m = z;
      }
      k.push_back(
          {lround((m[0] + .123456789) * 1e6), lround((m[1] + .123456789) * 1e6), lround((m[2] + .123456789) * 1e6)});
    }
  }
  sort(k.begin(), k.end());
  vector<long> r;
  for (auto& x : k) r.insert(r.end(), x.begin(), x.end());
  return r;
}
bool meet(const Chord& x, const Chord& y, const vector<V2>& corners) {
  V2 d = {x.b[0] - x.a[0], x.b[1] - x.a[1]}, e = {y.b[0] - y.a[0], y.b[1] - y.a[1]},
     g = {y.a[0] - x.a[0], y.a[1] - x.a[1]};
  double D = cr(d, e);
  if (fabs(D) < 1e-10) return false;
  double s = cr(g, e) / D, t = cr(g, d) / D;
  if (s < -E || s > 1 + E || t < -E || t > 1 + E) return false;
  V2 p = {x.a[0] + s * d[0], x.a[1] + s * d[1]};
  for (auto& c : corners)
    if (hypot(p[0] - c[0], p[1] - c[1]) < 1e-7) return false;
  return true;
}
bool cross(const Seg& s, const Seg& t) {
  for (auto& x : s.c)
    for (auto& y : t.c)
      if (x.f == y.f && meet(x, y, loc[x.f])) return true;
  return false;
}
void add(Seg s) {
  for (size_t i = 0; i < s.c.size(); i++)
    for (size_t j = i + 1; j < s.c.size(); j++)
      if (s.c[i].f == s.c[j].f && s.L > 0 && meet(s.c[i], s.c[j], loc[s.c[i].f])) {
        selfcross++;
        return;
      }
  auto k = key(s.c);
  if (ids.count(k)) return;
  ids[k] = seg.size();
  seg.push_back(s);
}
struct Pl {
  int f;
  double c, s, x, y;
};
vector<Pl> st;
V2 put(const Pl& p, V2 z) { return {p.c * z[0] - p.s * z[1] + p.x, p.s * z[0] + p.c * z[1] + p.y}; }
V2 back(const Pl& p, V2 z) {
  double X = z[0] - p.x, Y = z[1] - p.y;
  return {p.c * X + p.s * Y, -p.s * X + p.c * Y};
}
vector<int> inE;
int src;
double off;
void hit(int i) {  // straight segment from the origin to corner i of the last face
  const Pl& p = st.back();
  V2 Y = put(p, loc[p.f][i]);
  double L = hypot(Y[0], Y[1]);
  if (L > MAX) return;
  Seg s;
  s.u = src;
  s.w = F[p.f][i];
  s.L = L;
  V2 a = {0, 0};
  for (size_t k = 0; k < st.size(); k++) {
    V2 b = Y;
    if (k + 1 < st.size()) {
      int f = st[k + 1].f, j = inE[k + 1];
      V2 A = put(st[k + 1], loc[f][j]), B = put(st[k + 1], loc[f][(j + 1) % F[f].size()]);
      V2 d = {B[0] - A[0], B[1] - A[1]};
      double t = cr(A, Y) / -cr(d, Y);
      b = {A[0] + t * d[0], A[1] + t * d[1]};
    }
    s.c.push_back({st[k].f, back(st[k], a), back(st[k], b)});
    a = b;
  }
  V2 o = back(st[0], Y);
  (void)o;
  double A0 = atan2(Y[1], Y[0]);
  if (A0 < -E) A0 += 2 * PI;
  s.au = off + A0;
  int m = F[p.f].size();
  V2 q = put(p, loc[p.f][(i + 1) % m]);
  double w = atan2(-Y[1], -Y[0]) - atan2(q[1] - Y[1], q[0] - Y[0]);
  while (w < 0) w += 2 * PI;
  while (w >= 2 * PI) w -= 2 * PI;
  s.aw = startAng[{s.w, p.f}] + w;
  add(s);
}
void go(V2 lo, V2 hi, int depth) {
  Pl p = st.back();
  int m = F[p.f].size(), in = inE.back();
  if (depth > 200) {
    puts("too deep");
    exit(1);
  }
  vector<V2> z(m);
  for (int i = 0; i < m; i++) z[i] = put(p, loc[p.f][i]);
  for (int i = 0; i < m; i++) {
    if (depth > 0 && (i == in || i == (in + 1) % m)) continue;
    if (depth == 0 && F[p.f][i] == src) continue;
    if (cr(lo, z[i]) > E && cr(z[i], hi) > E) hit(i);
  }
  for (int i = 0; i < m; i++) {
    int j = (i + 1) % m;
    if (depth > 0 ? i == in : (F[p.f][i] == src || F[p.f][j] == src)) continue;
    V2 A = z[i], B = z[j];
    V2 l = cr(lo, A) > 0 ? A : lo, h = cr(B, hi) > 0 ? B : hi;
    if (cr(l, h) <= E * hypot(l[0], l[1]) * hypot(h[0], h[1])) continue;
    V2 d = {B[0] - A[0], B[1] - A[1]};
    auto at = [&](V2 r) {
      double t = cr(A, r) / -cr(d, r);
      return V2{A[0] + t * d[0], A[1] + t * d[1]};
    };
    V2 a = at(l), b = at(h);
    double t =
        -(a[0] * (b[0] - a[0]) + a[1] * (b[1] - a[1])) / max(1e-300, pow(b[0] - a[0], 2) + pow(b[1] - a[1], 2));
    t = min(1.0, max(0.0, t));
    if (hypot(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])) > MAX) continue;
    auto g = edge.at({F[p.f][j], F[p.f][i]});
    int f = g.first, k = g.second, k2 = (k + 1) % F[f].size();
    V2 q0 = loc[f][k], q1 = loc[f][k2];
    double L = pow(q1[0] - q0[0], 2) + pow(q1[1] - q0[1], 2), vx = A[0] - B[0], vy = A[1] - B[1], ux = q1[0] - q0[0],
           uy = q1[1] - q0[1];
    Pl n;
    n.f = f;
    n.c = (ux * vx + uy * vy) / L;
    n.s = (ux * vy - uy * vx) / L;
    n.x = B[0] - (n.c * q0[0] - n.s * q0[1]);
    n.y = B[1] - (n.s * q0[0] + n.c * q0[1]);
    st.push_back(n);
    inE.push_back(k);
    go(l, h, depth + 1);
    st.pop_back();
    inE.pop_back();
  }
}
int main(int c, char** v) {
  string s = v[1];
  MAX = atof(v[2]);
  double phi = (1 + sqrt(5)) / 2;
  if (s == "cube" || s.substr(0, 3) == "box") {
    double a = 1, b = 1, h = 1;
    if (s.substr(0, 4) == "box3") sscanf(s.c_str(), "box3:%lf:%lf:%lf", &a, &b, &h);
    else if (s != "cube") h = atof(s.c_str() + 4);
    for (int i = 0; i < 8; i++) P.push_back({(i & 1) * a - a / 2, (i >> 1 & 1) * b - b / 2, (i >> 2) * h - h / 2});
  }
  if (s == "octa")
    for (int i = 0; i < 3; i++)
      for (int g : {1, -1}) {
        V3 x = {0, 0, 0};
        x[i] = g / sqrt(2);
        P.push_back(x);
      }
  if (s == "icosa")
    for (int i = 0; i < 3; i++)
      for (int g : {1, -1})
        for (int k : {1, -1}) {
          V3 x = {0, 0, 0};
          x[i] = g * .5;
          x[(i + 1) % 3] = k * phi / 2;
          P.push_back(x);
        }
  if (s == "dodeca") {
    double e = phi / 2;
    for (int i = 0; i < 8; i++) P.push_back({(i & 1 ? 1 : -1) * e, (i & 2 ? 1 : -1) * e, (i & 4 ? 1 : -1) * e});
    for (int i = 0; i < 3; i++)
      for (int g : {1, -1})
        for (int k : {1, -1}) {
          V3 x = {0, 0, 0};
          x[i] = g / phi * e;
          x[(i + 1) % 3] = k * phi * e;
          P.push_back(x);
        }
  }
  int n = P.size();
  set<set<int>> seen;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      for (int k = 0; k < n; k++) {
        if (i == j || j == k || i == k) continue;
        V3 m = crs(sub(P[j], P[i]), sub(P[k], P[i]));
        if (len(m) < 1e-6) continue;
        bool ok = true;
        set<int> on;
        for (int q = 0; q < n; q++) {
          double d = dot(m, sub(P[q], P[i])) / len(m);
          if (d > 1e-7) ok = false;
          if (fabs(d) < 1e-7) on.insert(q);
        }
        if (!ok || !seen.insert(on).second) continue;
        V3 o = {0, 0, 0};
        for (int q : on)
          for (int t = 0; t < 3; t++) o[t] += P[q][t] / on.size();
        V3 x = sub(P[*on.begin()], o);
        for (auto& t : x) t /= 1;
        double L = len(x);
        for (auto& t : x) t /= L;
        for (auto& t : m) t /= 1;
        double Lm = len(m);
        for (auto& t : m) t /= Lm;
        V3 y = crs(m, x);
        vector<pair<double, int>> r;
        for (int q : on) r.push_back({atan2(dot(sub(P[q], o), y), dot(sub(P[q], o), x)), q});
        sort(r.begin(), r.end());
        vector<int> f;
        vector<V2> l;
        for (auto& z : r) {
          f.push_back(z.second);
          l.push_back({dot(sub(P[z.second], o), x), dot(sub(P[z.second], o), y)});
        }
        F.push_back(f);
        loc.push_back(l);
        frame.push_back({o, x, y});
      }
  for (size_t f = 0; f < F.size(); f++)
    for (size_t i = 0; i < F[f].size(); i++) edge[{F[f][i], F[f][(i + 1) % F[f].size()]}] = {(int)f, (int)i};
  total.assign(n, 0);
  vector<vector<pair<int, int>>> round(n);
  for (int q = 0; q < n; q++) {
    int f = -1, i = -1;
    for (size_t g = 0; g < F.size() && f < 0; g++)
      for (size_t t = 0; t < F[g].size(); t++)
        if (F[g][t] == q) {
          f = g;
          i = t;
          break;
        }
    int f0 = f;
    do {
      int m = F[f].size();
      round[q].push_back({f, i});
      startAng[{q, f}] = total[q];
      V2 o = loc[f][i], a = loc[f][(i + 1) % m], b = loc[f][(i + m - 1) % m];
      V2 x = {a[0] - o[0], a[1] - o[1]}, y = {b[0] - o[0], b[1] - o[1]};
      total[q] += atan2(cr(x, y), x[0] * y[0] + x[1] * y[1]);
      auto g = edge.at({q, F[f][(i + m - 1) % m]});
      f = g.first;
      i = g.second;
    } while (f != f0);
  }
  for (int q = 0; q < n; q++)
    for (auto& r : round[q]) {
      int f = r.first, i = r.second, m = F[f].size();
      V2 o = loc[f][i], a = loc[f][(i + 1) % m];
      double L = hypot(a[0] - o[0], a[1] - o[1]);  // edge from q along the first side of the face
      {
        auto g = edge.at({F[f][(i + 1) % m], q});
        int f2 = g.first, k = g.second;
        Seg s;
        s.u = q;
        s.w = F[f][(i + 1) % m];
        s.L = L;
        s.au = startAng[{q, f}];
        s.aw = startAng[{s.w, f2}];
        s.c = {{f, o, a}, {f2, loc[f2][k], loc[f2][(k + 1) % F[f2].size()]}};
        if (L <= MAX) add(s);
      }
      Pl p;
      p.f = f;
      p.c = (a[0] - o[0]) / L;
      p.s = -(a[1] - o[1]) / L;
      p.x = -(p.c * o[0] - p.s * o[1]);
      p.y = -(p.s * o[0] + p.c * o[1]);
      src = q;
      off = startAng[{q, f}];
      st = {p};
      inE = {-1};
      go(put(p, a), put(p, loc[f][(i + m - 1) % m]), 0);
    }
  int N = seg.size();
  vector<signed char> X((size_t)N * N, -1);
  auto crossing = [&](int a, int b) {
    auto& z = X[(size_t)a * N + b];
    if (z < 0) {
      z = cross(seg[a], seg[b]);
      X[(size_t)b * N + a] = z;
    }
    return z == 1;
  };
  struct D {
    int id, to;
    double out, in;
  };
  vector<vector<D>> go_(n);
  double longest = 0;
  for (int i = 0; i < N; i++) {
    auto& z = seg[i];
    go_[z.u].push_back({i, z.w, z.au, z.aw});
    go_[z.w].push_back({i, z.u, z.aw, z.au});
  }
  auto fits = [&](int q, double in, double out) {
    double d = fmod(out - in, total[q]);
    if (d < 0) d += total[q];
    return d <= PI + 1e-8 && total[q] - d <= PI + 1e-8;
  };
  set<vector<int>> loops;
  vector<int> ch;
  vector<char> used(n, 0);
  struct R {
    static void rec(const vector<vector<D>>& g, decltype(crossing)& cx, decltype(fits)& ft, set<vector<int>>& loops,
                    vector<int>& ch, vector<char>& used, int s, double first, int at, double in) {
      for (auto& d : g[at]) {
        if (!ch.empty() && !ft(at, in, d.out)) continue;
        if (d.to < s || (d.to != s && used[d.to])) continue;
        if (find(ch.begin(), ch.end(), d.id) != ch.end()) continue;
        double f = ch.empty() ? d.out : first;
        if (d.to == s && !ft(s, d.in, f)) continue;
        bool bad = false;
        for (int x : ch)
          if (cx(x, d.id)) {
            bad = true;
            break;
          }
        if (bad) continue;
        ch.push_back(d.id);
        if (d.to == s) {
          auto k = ch;
          sort(k.begin(), k.end());
          loops.insert(k);
        } else {
          used[d.to] = 1;
          rec(g, cx, ft, loops, ch, used, s, f, d.to, d.in);
          used[d.to] = 0;
        }
        ch.pop_back();
      }
    }
  };
  for (int q = 0; q < n; q++) {
    used[q] = 1;
    R::rec(go_, crossing, fits, loops, ch, used, q, 0, q, 0);
  }
  // symmetries: matrices that map three independent corners to corners and all corners to corners
  int i0 = 0, i1 = -1, i2 = -1;
  for (int a = 1; a < n && i2 < 0; a++)
    for (int b = a + 1; b < n && i2 < 0; b++)
      if (fabs(dot(P[0], crs(P[a], P[b]))) > 1e-6) {
        i1 = a;
        i2 = b;
      }
  vector<array<V3, 3>> G;
  double Dt = dot(P[i0], crs(P[i1], P[i2]));
  V3 r0 = crs(P[i1], P[i2]), r1 = crs(P[i2], P[i0]), r2 = crs(P[i0], P[i1]);
  for (int a = 0; a < n; a++)
    for (int b = 0; b < n; b++)
      for (int d = 0; d < n; d++) {
        array<V3, 3> M;
        for (int t = 0; t < 3; t++)
          for (int k = 0; k < 3; k++) M[t][k] = (P[a][t] * r0[k] + P[b][t] * r1[k] + P[d][t] * r2[k]) / Dt;
        bool ok = true;
        for (int t = 0; t < 3; t++)
          for (int k = 0; k < 3; k++)
            if (fabs(dot(M[t], M[k]) - (t == k)) > 1e-7) ok = false;
        for (int q = 0; q < n && ok; q++) {
          V3 z = {dot(M[0], P[q]), dot(M[1], P[q]), dot(M[2], P[q])};
          bool h = false;
          for (auto& w : P)
            if (len(sub(z, w)) < 1e-7) h = true;
          ok = h;
        }
        if (s.substr(0, 4) == "box:" && fabs(fabs(M[2][2]) - 1) > 1e-7) ok = false;  // an upright box, also for H = 1
        if (ok) G.push_back(M);
      }
  vector<vector<int>> perm;
  for (auto& M : G) {
    vector<int> p;
    for (auto& z : seg) {
      auto it = ids.find(key(z.c, &M));
      if (it == ids.end()) {
        puts("image of a segment not found");
        return 1;
      }
      p.push_back(it->second);
    }
    perm.push_back(p);
  }
  set<vector<int>> classes;
  map<int, int> bycorners;
  for (auto& l : loops) {
    vector<int> best;
    for (auto& p : perm) {
      vector<int> k;
      for (int x : l) k.push_back(p[x]);
      sort(k.begin(), k.end());
      if (best.empty() || k < best) best = k;
    }
    if (classes.insert(best).second) { bycorners[l.size()]++; }
    for (int x : l) longest = max(longest, seg[x].L);
  }
  printf(
      "%s length<=%g faces %zu symmetries %zu segments %d (self-crossing %ld) loops %zu up to symmetry %zu longest "
      "segment used %.5f by corners:",
      s.c_str(), MAX, F.size(), G.size(), N, selfcross, loops.size(), classes.size(), longest);
  for (auto& b : bycorners) printf(" %d:%d", b.first, b.second);
  puts("");
}
