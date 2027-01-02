// contour.hpp -- time-ordered products on an arbitrary contour, evaluated on the closed walks of upmr/sampler.hpp.
//
// A contour is a list of legs e^{C H} (C any complex number) and operators, in the order in which they act:
//     T = factor * Tr[ ... O_2 e^{C_2 H} O_1 e^{C_1 H} ].
// On a closed walk z_0 -> ... -> z_q of Hamiltonian hops with energies E_0..E_q, a leg that starts at node i and ends at
// node j contributes the divided difference e^{C[E_i..E_j]}, a diagonal operator its value at the node where two legs
// meet, and an off-diagonal operator replaces a "tail" of Hamiltonian hops, exactly as in the static estimators of upmr
// (ObsGroup in model.hpp). The sum over all cuts is done by carrying one number per node through the contour, so its cost
// is quadratic in q (storage linear). Operators integrated along a leg extend the node list of that leg (frequencies shift its nodes).
//
// One leg maps u_i to sum_i u_i r^{j-i} e^{C[E_i..E_j]}. This is the Taylor state of I. Hen, "Divided Differences",
// Prop. 9.9 (upmr/ddstate.hpp), with complex C and a source u_j added at every node:
//     w_m(j) = (C/m) [ (E_j - c) w_{m-1}(j) + r w_{m-1}(j-1) ],   w_0(j) = u_j,   result e^{Cc} sum_m w_m(j).
// The hop scale r ~ q / sum|C| keeps the numbers of order one at any q, so the truncation error is relative.
#pragma once
#include "upmr/bin_error.hpp"
#include "upmr/sampler.hpp"

// ---------------------------------------------------------------- expressions: numbers, i, pi, beta, parameters, + - * / ( )
struct Expr {
    std::string s; size_t p = 0; const std::map<std::string, double>& var;
    Expr(const std::string& t, const std::map<std::string, double>& v) : s(t), var(v) {}
    [[noreturn]] void bad() { die("cannot read expression " + s); throw 0; }
    cplx eval() { cplx x = sum(); if (p != s.size()) bad(); return x; }
    cplx sum() { cplx x = prod(); while (p < s.size() && (s[p] == '+' || s[p] == '-')) { char c = s[p++]; cplx y = prod(); x = c == '+' ? x + y : x - y; } return x; }
    cplx prod() { cplx x = atom(); while (p < s.size() && (s[p] == '*' || s[p] == '/')) { char c = s[p++]; cplx y = atom(); x = c == '*' ? x * y : x / y; } return x; }
    cplx atom() {
        if (p >= s.size()) bad();
        if (s[p] == '-') { p++; return -atom(); }
        if (s[p] == '+') { p++; return atom(); }
        if (s[p] == '(') { p++; cplx x = sum(); if (p >= s.size() || s[p] != ')') bad(); p++; return x; }
        if (isdigit(s[p]) || s[p] == '.') { size_t n; double x = std::stod(s.substr(p), &n); p += n; return x; }
        std::string id; while (p < s.size() && (isalnum(s[p]) || s[p] == '_')) id += s[p++];
        if (id == "i") return cplx(0, 1);
        if (id == "pi") return std::acos(-1.0);
        auto it = var.find(id); if (it == var.end()) die("unknown name '" + id + "' in expression " + s);
        return it->second;
    }
};

struct Insertion { int op; cplx freq; };                       // operator integrated along a leg, with factor e^{freq z}
struct Element { bool leg; int op = -1; cplx C = 0; std::vector<Insertion> ins; };
struct Contour { std::string name; cplx factor = 1; std::vector<Element> el; };

// File format (one or more contours; '#' starts a comment):
//     contour NAME
//     factor EXPR
//     leg EXPR [int OP[:FREQ] ...]
//     op OP
static std::vector<Contour> load_contours(const std::string& fn, const std::map<std::string, double>& var, const std::string& suffix,
                                          const std::function<int(const std::string&)>& find_obs) {
    std::ifstream in(fn); if (!in) die("cannot open " + fn);
    std::vector<Contour> out; std::string line;
    while (std::getline(in, line)) {
        line = line.substr(0, line.find('#')); std::istringstream is(line); std::string kw, x; if (!(is >> kw)) continue;
        if (kw == "contour") { out.emplace_back(); if (!(is >> out.back().name)) die("contour needs a name"); out.back().name += suffix; continue; }
        if (out.empty()) die(fn + ": the first line must be 'contour NAME'");
        Contour& K = out.back(); if (!(is >> x)) die("missing argument: " + line);
        if (kw == "factor") K.factor *= Expr(x, var).eval();
        else if (kw == "op") { Element e; e.leg = false; e.op = find_obs(x); K.el.push_back(e); }
        else if (kw == "leg") {
            Element e; e.leg = true; e.C = Expr(x, var).eval(); std::string w;
            if (is >> w) {
                if (w != "int") die("expected 'int' in: " + line);
                while (is >> w) { size_t c = w.find(':'); Insertion I{find_obs(w.substr(0, c)), 0.0}; if (c != std::string::npos) I.freq = Expr(w.substr(c + 1), var).eval(); e.ins.push_back(I); }
                if (e.ins.empty()) die("'int' needs operators in: " + line);
            }
            K.el.push_back(e); continue;
        } else die("unknown keyword " + kw);
        if (is >> x) die("extra text in: " + line);
    }
    if (out.empty()) die("no contour in " + fn);
    return out;
}

struct ContourSum {
    const Model& m; Sampler& s; std::vector<Contour> K; bool origin_sum = false;
    std::vector<int> used;                                      // observables that appear on some contour
    struct Jump { int from, len; cplx c; };
    std::vector<std::vector<cplx>> dg; std::vector<std::vector<Jump>> jp; std::vector<double> big;   // per used observable
    std::vector<int> slot; std::vector<cplx> u, w, wn, sum_;
    std::vector<double> E; double tmax = 0;                     // tmax: longest step in units of the leg norm
    double theta_max = 3.0; long evals = 0;

    ContourSum(const Model& mm, Sampler& ss) : m(mm), s(ss) {}
    void setup() {
        slot.assign(m.obs.size(), -1);
        auto use = [&](int o) { if (slot[o] < 0) { slot[o] = used.size(); used.push_back(o); } };
        for (auto& k : K) for (auto& e : k.el) { if (e.leg) for (auto& i : e.ins) use(i.op); else use(e.op); }
        dg.resize(used.size()); jp.resize(used.size()); big.resize(used.size());
    }
    // operator values on the nodes of the walk, and off-diagonal operators as jumps over the hops they replace
    void operators() {
        const int q = s.q(), nc = m.nc; std::vector<int> t;
        for (size_t a = 0; a < used.size(); a++) {
            const Obs& O = m.obs[used[a]]; dg[a].assign(2 * q + 1, 0.0); jp[a].clear(); big[a] = 0;
            for (int j = 0; j <= q; j++) {
                const int* z = s.st(j);
                if (!O.diag.empty()) { cplx v = m.obs_diag(O, z); dg[a][j] = v; if (j) dg[a][std::min(2 * q, j + q)] = v; big[a] = std::max(big[a], std::abs(v)); }
                if (j == q) break;
                for (auto& G : O.groups) for (auto& T : G.tails) {
                    const int L = T.size(); if (L > q || (!origin_sum && j + L > q)) continue;
                    t.resize(L); for (int k = 0; k < L; k++) t[k] = s.word[(j + k) % q];
                    if (L > 1) std::sort(t.begin(), t.end());
                    bool same = true; if (L == 1) same = t[0] == T[0]; else { std::vector<int> T2 = T; std::sort(T2.begin(), T2.end()); same = T2 == t; }
                    if (!same) continue;
                    cplx c = m.obs_group(G, z); if (c == 0.0) continue;
                    for (int k = 0; k < L; k++) c /= s.A[(j + k) % q];
                    if (G.norm) c /= (double)m.n_valid(G, z);
                    jp[a].push_back({j, L, c}); big[a] = std::max(big[a], std::abs(c));
                }
            }
            if (origin_sum) { size_t n = jp[a].size(); for (size_t k = 0; k < n; k++) { Jump J = jp[a][k]; J.from += q; jp[a].push_back(J); } }
        }
        (void)nc;
    }
    // out += f * O v, on nodes o..o+q
    void act(int a, int o, int q, double r, cplx f, const cplx* v, cplx* out) const {
        for (int j = 0; j <= q; j++) out[j] += f * dg[a][o + j] * v[j];
        for (auto& J : jp[a]) { int i = J.from - o; if (i < 0 || i + J.len > q) continue; cplx c = f * J.c; for (int k = 0; k < J.len; k++) c *= r; out[i + J.len] += c * v[i]; }
    }
    // e^{C[...]} applied to u (q+1 numbers) on nodes o..o+q; returns the logarithm of the factor left out
    cplx leg(const Element& e, int o, int q, double r) {
        if (e.C == 0.0) { if (!e.ins.empty()) std::fill(u.begin(), u.end(), 0.0); return 0.0; }
        const int n = q + 1, B = e.ins.size() + 1; const double aC = std::abs(e.C);
        double lo = E[o], hi = E[o]; for (int j = 1; j <= q; j++) { lo = std::min(lo, E[o + j]); hi = std::max(hi, E[o + j]); }
        // imaginary-time legs: all terms nonnegative (stable); real-time legs: centered nodes
        const bool im = std::fabs(e.C.real()) >= std::fabs(e.C.imag()); const double c = im ? (e.C.real() < 0 ? hi : lo) : 0.5 * (lo + hi);
        std::vector<cplx> om(B, 0.0); double omax = 0; for (int b = B - 2; b >= 0; b--) { om[b] = om[b + 1] + e.ins[b].freq; omax = std::max(omax, std::abs(om[b])); }
        const double nrm = aC * ((im ? hi - lo : 0.5 * (hi - lo)) + omax + r * (B > 1 ? 2 : 1));
        const int st = std::max(1, (int)std::ceil(nrm / theta_max)); const double th = nrm / st; const cplx h = e.C / (double)st;
        int M = 1; for (double x = th; x > 1e-18; M++) x *= th / (M + 1);
        const size_t N = (size_t)n * B; w.assign(N, 0.0); std::copy(u.begin(), u.end(), w.begin()); wn.resize(N); sum_ = w; double lf = 0;
        std::vector<double> scale(B, 1.0); for (int b = 1; b < B; b++) scale[b] = std::max(big[slot[e.ins[b - 1].op]], 1e-300);
        for (int k = 0; k < st; k++) {
            if (k) w = sum_;
            for (int mm = 1; mm <= M; mm++) {
                const cplx f = h / (double)mm; const double fr = f.real(), fi = f.imag();
                for (int b = 0; b < B; b++) {
                    const cplx* a = &w[(size_t)b * n]; cplx* z = &wn[(size_t)b * n]; const double* Eo = &E[o];
                    if (om[b] == 0.0) {
                        double pr = 0, pi = 0;
                        for (int j = 0; j < n; j++) {
                            const double d = Eo[j] - c, ar = a[j].real(), ai = a[j].imag(), x = d * ar + r * pr, y = d * ai + r * pi; pr = ar; pi = ai;
                            z[j] = cplx(fr * x - fi * y, fr * y + fi * x);
                        }
                    } else { cplx pv = 0; for (int j = 0; j < n; j++) { z[j] = f * ((Eo[j] - c + om[b]) * a[j] + r * pv); pv = a[j]; } }
                    if (b) act(slot[e.ins[b - 1].op], o, q, r, f * r / scale[b], &w[(size_t)(b - 1) * n], z);
                }
                w.swap(wn); for (size_t j = 0; j < N; j++) sum_[j] += w[j];
            }
            if (k + 1 < st) { double x = 0; for (auto& v : sum_) x = std::max(x, std::max(std::fabs(v.real()), std::fabs(v.imag()))); if (x > 1e100) { for (auto& v : sum_) v /= x; lf += std::log(x); } }
        }
        std::copy(sum_.end() - n, sum_.end(), u.begin());
        for (int b = 1; b < B; b++) lf += std::log(scale[b] / r);
        return e.C * c + lf;
    }
    // sum over all cuts for the contour k with the trace opened at node o: r^{-q} e^{lf} u_q, returned relative to e^{ref}
    cplx cuts(const Contour& k, int o, double ref) {
        const int q = s.q(); double T = 0; for (auto& e : k.el) if (e.leg) T += std::abs(e.C);
        const double r = T > 0 ? std::max(1, q) / T : 1.0; u.assign(q + 1, 0.0); u[0] = 1.0; cplx lf = -ref - q * std::log(r);
        for (auto& e : k.el) {
            if (e.leg) lf += leg(e, o, q, r);
            else { wn.assign(q + 1, 0.0); act(slot[e.op], o, q, r, 1.0, u.data(), wn.data()); std::copy(wn.begin(), wn.begin() + q + 1, u.begin()); }
            double x = 0; for (auto& v : u) x = std::max(x, std::abs(v)); if (x == 0) return 0.0;
            for (auto& v : u) v /= x; lf += std::log(x);
        }
        return u[q] == 0.0 ? cplx(0.0) : k.factor * u[q] * std::exp(lf);
    }
    // Sum over all cuts of the MODULUS of each term (origin at node 0): the weight of a walk if the cuts were sampled
    // instead of summed. Every leg is applied to one unit source per node, which gives all divided differences
    // e^{C[E_i..E_j]}; the cost is therefore quadratic in q. Legs with integrated operators are not supported.
    double cuts_abs(const Contour& k, double ref) {
        const int q = s.q(); double T = 0; for (auto& e : k.el) if (e.leg) T += std::abs(e.C);
        const double r = T > 0 ? std::max(1, q) / T : 1.0; std::vector<double> a(q + 1, 0.0), b(q + 1); a[0] = 1.0; double lf = -ref - q * std::log(r);
        std::vector<cplx> col((size_t)(q + 1) * (q + 1)); std::vector<double> lg(q + 1);
        for (auto& e : k.el) {
            std::fill(b.begin(), b.end(), 0.0);
            if (e.leg) {
                if (!e.ins.empty()) die("--cut-moduli: legs with integrated operators are not supported");
                double L = -1e300;
                for (int i = 0; i <= q; i++) { if (a[i] == 0) { lg[i] = -1e300; continue; } u.assign(q + 1, 0.0); u[i] = 1.0; lg[i] = leg(e, 0, q, r).real(); std::copy(u.begin(), u.begin() + q + 1, col.begin() + (size_t)i * (q + 1)); L = std::max(L, lg[i]); }
                for (int i = 0; i <= q; i++) { if (a[i] == 0) continue; const double f = a[i] * std::exp(lg[i] - L); const cplx* c = &col[(size_t)i * (q + 1)]; for (int j = i; j <= q; j++) b[j] += f * std::abs(c[j]); }
                lf += L;
            } else {
                const int o = slot[e.op];
                for (int j = 0; j <= q; j++) b[j] += std::abs(dg[o][j]) * a[j];
                for (auto& J : jp[o]) { if (J.from + J.len > q) continue; double c = std::abs(J.c); for (int n = 0; n < J.len; n++) c *= r; b[J.from + J.len] += c * a[J.from]; }
            }
            double x = 0; for (double v : b) x = std::max(x, v); if (x == 0) return 0.0;
            for (int j = 0; j <= q; j++) a[j] = b[j] / x; lf += std::log(x);
        }
        return std::abs(k.factor) * a[q] * std::exp(lf);
    }
    bool moduli = false; std::vector<double> xa;               // xa_k: sum over cuts of moduli, in the units of x_k
    // x_k = (sum over cuts) / |e^{-beta[E_0..E_q]}| for every contour, for the closed walk now held by the sampler
    void evaluate(std::vector<cplx>& x) {
        const int q = s.q(); const double ref = s.logG + q * s.lbeta; evals++;
        E.resize(2 * q + 1); for (int j = 0; j <= q; j++) { E[j] = s.En[j]; if (j) E[j + q] = s.En[j]; }
        operators(); x.resize(K.size()); const int no = origin_sum ? std::max(1, q) : 1;
        for (size_t k = 0; k < K.size(); k++) { cplx a = 0; for (int o = 0; o < no; o++) a += cuts(K[k], o, ref); x[k] = a / (double)no; }
        if (moduli) { xa.resize(K.size()); for (size_t k = 0; k < K.size(); k++) xa[k] = cuts_abs(K[k], ref); }
    }
};
