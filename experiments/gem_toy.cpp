// Experiment (not in CI): the caustic channel for a prism (BK7) or a diamond brilliant, three estimators, linear PFM output
// (Y in all channels) so scripts/region_bias.py (REGION_SCENE=1 for the gem) and tools/compare.cpp can be reused.
//   pt  : camera-side path tracing, cosine-sampled directions        ptg : directions aimed at the object's bounding sphere
//   lt  : light tracing (photons aimed at the bounding sphere, splatted to the camera)
// Events counted: floor seen directly -> 1..maxg glass interactions -> light.
// Build: g++ -std=c++20 -O2 experiments/gem_toy.cpp -o gem_toy
// Run:   ./gem_toy pt|ptg|lt prism|gem W H frames perPixel seed out.pfm [maxg]      ./gem_toy dump gem
// Gem: simplified round brilliant, table down / culet up, 0.05 above the floor, girdle radius 0.9, table radius 0.51,
//      crown height 0.29, pavilion depth 0.77 (octagonal: 30 triangles). Diamond: Peter's Sellmeier fit, n(589 nm) = 2.417.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <string>
#include <vector>

struct V { double x, y, z; };
static V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static V operator*(V a, double s) { return {a.x * s, a.y * s, a.z * s}; }
static double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
static V nrm(V a) { return a * (1 / std::sqrt(dot(a, a))); }
struct Tri { V a, b, c, n; };

static double lobe(double l, double mu, double s1, double s2) { double t = (l - mu) / (l < mu ? s1 : s2); return std::exp(-0.5 * t * t); }
static V xyzBar(double l) {
  return {1.056 * lobe(l, 599.8, 37.9, 31.0) + 0.362 * lobe(l, 442.0, 16.0, 26.7) - 0.065 * lobe(l, 501.1, 20.4, 26.2),
          0.821 * lobe(l, 568.8, 46.9, 40.5) + 0.286 * lobe(l, 530.9, 16.3, 31.1),
          1.217 * lobe(l, 437.0, 11.8, 36.0) + 0.681 * lobe(l, 459.0, 26.0, 13.8)};
}
static double pdfVis(double l) { double c = std::cosh(0.0072 * (l - 538.0)); return 0.0039398042 / (c * c); }
static double sampleVis(double u) { return 538.0 - 138.888889 * std::atanh(0.85691062 - 1.82750197 * u); }
static double bk7(double nm) {
  const double B[3] = {1.03961212, 0.231792344, 1.01046945}, C[3] = {0.00600069867, 0.0200179144, 103.560653};
  double l2 = nm * 1e-3; l2 *= l2; double s = 1; for (int i = 0; i < 3; ++i) s += B[i] * l2 / (l2 - C[i]); return std::sqrt(s);
}
static double diamond(double nm) { double l2 = nm * 1e-3; l2 *= l2; return std::sqrt(1 + 0.3306 * l2 / (l2 - 0.030625) + 4.3356 * l2 / (l2 - 0.011236)); }
static double lightSpectrum(double l) {
  const double C2 = 1.4387769e7, T = 6540.0;
  double p = std::pow(l / 560.0, -5.0) * (std::exp(C2 / (560.0 * T)) - 1.0) / (std::exp(C2 / (l * T)) - 1.0), u = (l - 540.0) / 45.0;
  return 0.958039 * p * (1.0 + 0.07 * std::exp(-0.5 * u * u));
}
static double fresnel(double cosI, double eta) {
  double s2 = std::fmax(0.0, 1 - cosI * cosI) / (eta * eta); if (s2 >= 1) return 1;
  double cosT = std::sqrt(1 - s2), rp = (eta * cosI - cosT) / (eta * cosI + cosT), rs = (cosI - eta * cosT) / (cosI + eta * cosT); return 0.5 * (rp * rp + rs * rs);
}

static std::vector<Tri> TRIS; static std::vector<V> VERTS; static bool GEM = false; static int MAXG = 11;
static double glassIor(double nm) { return GEM ? diamond(nm) : bk7(nm); }
static const double ALBEDO = 0.6, EMISSION = 12.0, EPS = 1e-3, LH = 1.5, A_LIGHT = 9.0;
static double yInt = 0;

static void addTri(V a, V b, V c, V cen) { V n = nrm(cross(b - a, c - a)); if (dot(n, (a + b + c) * (1.0 / 3) - cen) < 0) { n = n * -1.0; std::swap(b, c); } TRIS.push_back({a, b, c, n}); }
static void buildPrism() {
  const double s3 = std::sqrt(3.0); V v[6] = {{-1, 0, -1}, {1, 0, -1}, {0, s3, -1}, {-1, 0, 1}, {1, 0, 1}, {0, s3, 1}}, cen{0, s3 / 3, 0};
  int f[8][3] = {{0,1,2},{3,4,5},{0,1,4},{0,4,3},{1,2,5},{1,5,4},{2,0,3},{2,3,5}};
  for (auto& t : f) addTri(v[t[0]], v[t[1]], v[t[2]], cen);
  VERTS.assign(v, v + 6);
}
static void buildGem() {
  const double rg = 0.9, rt = 0.51, hc = 0.29, hp = 0.77, gap = 0.05; std::vector<V> T(8), G(8);
  double yT = gap, yG = gap + hc, yC = gap + hc + hp;
  for (int k = 0; k < 8; ++k) { double a = M_PI / 4 * k, b = a + M_PI / 8; T[k] = {rt * std::cos(a), yT, rt * std::sin(a)}; G[k] = {rg * std::cos(b), yG, rg * std::sin(b)}; }
  V C{0, yC, 0}, cen{0, (yT + yC) / 2, 0};
  for (int k = 1; k <= 6; ++k) addTri(T[0], T[k], T[k + 1], cen);
  for (int k = 0; k < 8; ++k) { int k1 = (k + 1) % 8; addTri(T[k], T[k1], G[k], cen); addTri(G[k], G[k1], T[k1], cen); addTri(G[k], G[k1], C, cen); }
  VERTS = T; VERTS.insert(VERTS.end(), G.begin(), G.end()); VERTS.push_back(C);
}
static bool hitGlass(V o, V d, double& tOut, V& nOut) {
  double best = 1e30; const Tri* h = nullptr;
  for (const Tri& T : TRIS) {
    V e1 = T.b - T.a, e2 = T.c - T.a, pv = cross(d, e2); double det = dot(e1, pv); if (std::fabs(det) < 1e-12) continue;
    double inv = 1 / det; V tv = o - T.a; double u = dot(tv, pv) * inv; if (u < 0 || u > 1) continue;
    V qv = cross(tv, e1); double v = dot(d, qv) * inv; if (v < 0 || u + v > 1) continue;
    double t = dot(e2, qv) * inv; if (t > 1e-6 && t < best) { best = t; h = &T; }
  }
  if (!h) return false; tOut = best; nOut = h->n; return true;
}

struct Cam { V fwd, right, up; double th, asp; int W, H; };
static const V EYE{0, 2.2, 7.5}, TARGET{0, 0.9, 0};
static Cam makeCam(int W, int H) { Cam c; c.fwd = nrm(TARGET - EYE); c.right = nrm(cross(c.fwd, V{0, 1, 0})); c.up = cross(c.right, c.fwd); c.th = std::tan(20.0 * M_PI / 180); c.asp = double(W) / H; c.W = W; c.H = H; return c; }
static V camDir(const Cam& c, double px, double py) { double u = px / c.W * 2 - 1, v = py / c.H * 2 - 1; return nrm(c.fwd + c.right * (u * c.th * c.asp) - c.up * (v * c.th)); }
static bool project(const Cam& c, V P, double& px, double& py, double& z) {
  V v = P - EYE; z = dot(v, c.fwd); if (z <= 1e-9) return false;
  px = (dot(v, c.right) / z / (c.th * c.asp) + 1) / 2 * c.W; py = (-dot(v, c.up) / z / c.th + 1) / 2 * c.H; return true;
}

using Rng = std::mt19937_64; static std::uniform_real_distribution<double> U01(0, 1);
// Luminance contribution of the chain o,d (leaving the floor) for wavelength lam: glass chain -> light. thr0 includes albedo and cos/pdf terms.
static double chainY(V o, V d, double lam, double pdfLam, double thr0, Rng& rng) {
  double thr = thr0; int glass = 0;
  for (int it = 0; it <= MAXG + 1; ++it) {
    double t; V n;
    if (!hitGlass(o, d, t, n)) {
      if (glass > 0 && d.y > 1e-9) { double tl = (4.0 - o.y) / d.y, hx = o.x + tl * d.x, hz = o.z + tl * d.z;
        if (std::fabs(hx) <= LH && std::fabs(hz) <= LH) return thr * EMISSION * lightSpectrum(lam) / pdfLam / yInt * xyzBar(lam).y; }
      return 0;
    }
    if (glass >= MAXG) return 0;
    V p = o + d * t; bool front = dot(d, n) < 0; V nf = front ? n : n * -1.0; ++glass;
    double nG = glassIor(lam), eta = front ? nG : 1.0 / nG, F = fresnel(-dot(d, nf), eta);
    if (U01(rng) < F) { d = d - nf * (2 * dot(nf, d)); o = p + nf * EPS; }
    else { double e = 1 / eta, k = 1 - e * e * (1 - dot(nf, d) * dot(nf, d)); V rd = d * e - nf * (e * dot(nf, d) + std::sqrt(std::fmax(0.0, k)));
           d = nrm(rd); thr /= eta * eta; o = p - nf * EPS; }
  }
  return 0;
}

int main(int argc, char** argv) {
  std::string mode = argv[1];
  if (mode == "dump") { GEM = true; buildGem(); for (V v : VERTS) std::printf("%.9f %.9f %.9f\n", v.x, v.y, v.z); return 0; }
  GEM = std::string(argv[2]) == "gem"; int W = atoi(argv[3]), H = atoi(argv[4]), F = atoi(argv[5]), per = atoi(argv[6]); unsigned seed = atoi(argv[7]);
  MAXG = GEM ? 48 : 11; if (argc > 9) MAXG = atoi(argv[9]);
  for (double l = 360; l < 830; l += 0.01) yInt += xyzBar(l).y * 0.01;
  if (GEM) buildGem(); else buildPrism();
  V cen{0, 0, 0}; for (V v : VERTS) cen = cen + v; cen = cen * (1.0 / VERTS.size()); double RB = 0; for (V v : VERTS) RB = std::fmax(RB, std::sqrt(dot(v - cen, v - cen))); RB *= 1.002;
  Cam cam = makeCam(W, H); Rng rng(9000 + seed); const double Apix = (2 * cam.th * cam.asp / W) * (2 * cam.th / H);
  std::vector<double> img(size_t(W) * H, 0.0);
  for (int f = 0; f < F; ++f) {
    if (mode == "pt" || mode == "ptg") {
      for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
        V d = camDir(cam, x + U01(rng), y + U01(rng)); if (d.y >= 0) continue;
        double tf = -EYE.y / d.y; V h = EYE + d * tf; if (std::fabs(h.x) > 6 || std::fabs(h.z) > 6) continue;
        double tp; V n; if (hitGlass(EYE, d, tp, n) && tp < tf) continue;            // the primary hit must be the floor
        V axis = cen - V{h.x, 0, h.z}; double Dg = std::sqrt(dot(axis, axis)); bool guided = (mode == "ptg") && Dg > RB * 1.001; double acc = 0;
        for (int k = 0; k < per; ++k) {
          double lam = sampleVis(U01(rng)), pl = pdfVis(lam); V o{h.x, EPS, h.z};
          if (!guided) { double r = std::sqrt(U01(rng)), phi = 2 * M_PI * U01(rng); V dd{r * std::cos(phi), std::sqrt(std::fmax(0.0, 1 - r * r)), r * std::sin(phi)}; acc += chainY(o, dd, lam, pl, ALBEDO, rng); continue; }
          V ax = axis * (1 / Dg); double ca = std::sqrt(1 - (RB / Dg) * (RB / Dg)), cosT = 1 - U01(rng) * (1 - ca), sinT = std::sqrt(1 - cosT * cosT), phi = 2 * M_PI * U01(rng);
          V t1 = nrm(std::fabs(ax.x) > 0.9 ? cross(ax, V{0, 1, 0}) : cross(ax, V{1, 0, 0})), t2 = cross(ax, t1);
          V dd = ax * cosT + t1 * (sinT * std::cos(phi)) + t2 * (sinT * std::sin(phi)); if (dd.y <= 0) continue;
          acc += chainY(o, dd, lam, pl, (ALBEDO / M_PI) * dd.y * 2 * M_PI * (1 - ca), rng);
        }
        img[size_t(y) * W + x] += acc / per;
      }
    } else {
      long N = long(per) * W * H;
      for (long i = 0; i < N; ++i) {
        V l{-1.5 + 3 * U01(rng), 4.0, -1.5 + 3 * U01(rng)}; V axis = cen - l; double D = std::sqrt(dot(axis, axis)); axis = axis * (1 / D);
        double ca = std::sqrt(1 - (RB / D) * (RB / D)), cosT = 1 - U01(rng) * (1 - ca), sinT = std::sqrt(1 - cosT * cosT), phi = 2 * M_PI * U01(rng);
        V t1 = nrm(std::fabs(axis.x) > 0.9 ? cross(axis, V{0, 1, 0}) : cross(axis, V{1, 0, 0})), t2 = cross(axis, t1);
        V d = axis * cosT + t1 * (sinT * std::cos(phi)) + t2 * (sinT * std::sin(phi)); double cosL = -d.y; if (cosL <= 0) continue;
        double pdfOm = 1 / (2 * M_PI * (1 - ca)), lam = sampleVis(U01(rng)), pl = pdfVis(lam), wph = EMISSION * lightSpectrum(lam) * cosL * A_LIGHT / pdfOm / pl;
        V o = l; int glass = 0; bool ok = false; V land{0, 0, 0};
        for (int it = 0; it <= MAXG + 1; ++it) {
          double t; V n; if (!hitGlass(o, d, t, n)) { if (glass >= 1 && d.y < -1e-9) { land = o + d * (-o.y / d.y); ok = true; } break; }
          if (glass >= MAXG) break;
          V p = o + d * t; bool front = dot(d, n) < 0; V nf = front ? n : n * -1.0; ++glass;
          double nG = glassIor(lam), eta = front ? nG : 1.0 / nG, F_ = fresnel(-dot(d, nf), eta);
          if (U01(rng) < F_) { d = d - nf * (2 * dot(nf, d)); o = p + nf * EPS; }
          else { double e = 1 / eta, k = 1 - e * e * (1 - dot(nf, d) * dot(nf, d)); V rd = d * e - nf * (e * dot(nf, d) + std::sqrt(std::fmax(0.0, k))); d = nrm(rd); o = p - nf * EPS; }
        }
        if (!ok || std::fabs(land.x) > 6 || std::fabs(land.z) > 6) continue;
        double px, py, z; if (!project(cam, land, px, py, z)) continue; int ix = int(std::floor(px)), iy = int(std::floor(py)); if (ix < 0 || iy < 0 || ix >= W || iy >= H) continue;
        V dir = nrm(land - EYE); double tp, dist = std::sqrt(dot(land - EYE, land - EYE)); V n; if (hitGlass(EYE, dir, tp, n) && tp < dist - 1e-4) continue;
        img[size_t(iy) * W + ix] += (ALBEDO / M_PI) * wph * ((EYE.y - land.y) / (z * z * z * Apix)) * xyzBar(lam).y / yInt / double(N);
      }
    }
  }
  std::ofstream out(argv[8], std::ios::binary); out << "PF\n" << W << " " << H << "\n-1.0\n";
  for (int y = H - 1; y >= 0; --y) for (int x = 0; x < W; ++x) { float v = float(img[size_t(y) * W + x] / F); for (int c = 0; c < 3; ++c) out.write((char*)&v, 4); }
  double tot = 0; for (double v : img) tot += v; std::printf("%s %s maxg=%d: mean pixel Y = %.6f\n", mode.c_str(), GEM ? "gem" : "prism", MAXG, tot / F / (double(W) * H));
}
