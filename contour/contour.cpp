// contour.cpp -- correlation functions on arbitrary time contours by permutation-matrix-representation QMC.
// The Hamiltonian classes, updates and thermal weights are those of upmr-qmc (upmr/, unmodified). See README.md.
#include "contour.hpp"
#include "upmr/flip_cluster.hpp"
#include <memory>
#include <chrono>

static std::vector<std::string> av;
static bool has(const char* k) { for (auto& a : av) if (a == k) return true; return false; }
static std::string arg(const char* k, const std::string& d) { for (size_t i = 0; i + 1 < av.size(); i++) if (av[i] == k) return av[i + 1]; return d; }
static double argd(const char* k, double d) { std::string s = arg(k, ""); return s.empty() ? d : std::stod(s); }
static std::vector<std::string> all(const char* k) { std::vector<std::string> r; for (size_t i = 0; i + 1 < av.size(); i++) if (av[i] == k) r.push_back(av[i + 1]); return r; }
static std::vector<std::string> split(const std::string& s, char c) { std::vector<std::string> r; std::string x; std::istringstream is(s); while (std::getline(is, x, c)) if (!x.empty()) r.push_back(x); return r; }

static void usage() {
    printf("usage: contour (--spec FILE | --pauli H.txt [--pobs NAME=FILE ...]) --beta B --contour FILE [options]\n"
           "  --set NAME=VALUE         parameter used in the contour file (repeatable)\n"
           "  --scan NAME=V1,V2,...    evaluate every contour at each value\n"
           "  --guide contour|thermal|cuts  sampling weight (default contour); cuts: moduli of the single terms, summed over cuts\n"
           "  --cut-moduli             also measure the sum over cuts of the moduli of the single terms (quadratic cost in q)\n"
           "  --origin one|sum         open the trace at one node, or average over all q cyclic positions (default one)\n"
           "  --inner K                thermal updates per contour test (default 1)\n"
           "  --flip P                 with probability P the proposal is one spin-flip cluster draw (default 0: off)\n"
           "  --sweeps N --therm N --bins N --seed N --moves LIST --tmax 3|4\n"
           "  --enumerate L            exact sum over all closed walks with at most L hops (tests)\n");
}

int main(int argc, char** argv) {
    av.assign(argv, argv + argc); if (argc < 2 || has("--help") || has("-h")) { usage(); return 0; }
    divdiff_init(); Model m;
    if (!arg("--spec", "").empty()) m.load_spec(arg("--spec", ""));
    else if (!arg("--pauli", "").empty()) { m.load_pauli(arg("--pauli", "")); for (auto& p : all("--pobs")) { auto kv = split(p, '='); if (kv.size() != 2) die("--pobs NAME=FILE"); m.add_pauli_obs(kv[0], kv[1]); } }
    else { usage(); return 1; }
    m.finalize(); const double beta = argd("--beta", 1.0); if (!(beta > 0)) die("--beta must be positive");
    Sampler S(m, beta, (unsigned long)argd("--seed", 1)); MoveSet& mv = S.mv; mv = MoveSet{false, false, false, false, false, false, false, false, false, false, false, false, false};
    const std::string ml = arg("--moves", "basis,basislab,swap,pair,sep,reroot,sub,worm");
    for (auto& x : split(ml, ',')) {
        if (x == "basis") mv.basis = true; else if (x == "basislab") mv.basislab = true; else if (x == "swap") mv.swap = true; else if (x == "pair") mv.pair = true;
        else if (x == "sep") mv.sep = true; else if (x == "sub") mv.sub = true; else if (x == "reroot") mv.reroot = true; else if (x == "reroot_hb") mv.reroot_hb = true;
        else if (x == "reversal") mv.rev = true; else if (x == "exchange") mv.exch = true; else if (x == "worm") mv.worm = true; else if (x == "rotate") mv.rot = true;
        else die("unknown move " + x);
    }
    S.lkap = std::log(1.0 / std::max(1, m.nc)); S.refresh_kernel();
    if (mv.sub) m.make_templates((int)argd("--tmax", 4), S.templ, S.tinv);
    S.make_menu();
    // Spin-flip cluster draws (upmr/flip_cluster.hpp) as proposals. Each proposal is either the usual thermal kernel or one
    // cluster draw, chosen at random with fixed probabilities, so the proposal stays reversible for |W_thermal|.
    const double pflip = argd("--flip", 0.0); if (!(pflip >= 0 && pflip < 1)) die("--flip must lie in [0, 1)");
    std::unique_ptr<TimedWalk> walk; std::unique_ptr<FlipCluster> flip;
    if (pflip > 0) { walk.reset(new TimedWalk(S)); flip.reset(new FlipCluster(*walk)); }
    long ftried = 0, facc = 0;
    long ob = 0; if (m.selftest(S.rng, 500, &ob)) die("Hermitian pairing check failed");
    if (ob) fprintf(stderr, "warning: some off-diagonal observable terms are nonzero where no tail of Hamiltonian hops is supported; their estimators are biased\n");

    // ---- contours
    ContourSum X(m, S); std::map<std::string, double> var{{"beta", beta}};
    for (auto& p : all("--set")) { auto kv = split(p, '='); if (kv.size() != 2) die("--set NAME=VALUE"); var[kv[0]] = std::stod(kv[1]); }
    auto fo = [&](const std::string& n) { for (size_t i = 0; i < m.obs.size(); i++) if (m.obs[i].name == n) return (int)i; die("unknown observable " + n); return -1; };
    const std::string cf = arg("--contour", ""), sc = arg("--scan", ""); if (cf.empty()) die("--contour FILE is required");
    if (sc.empty()) X.K = load_contours(cf, var, "", fo);
    else { auto kv = split(sc, '='); if (kv.size() != 2) die("--scan NAME=V1,V2,..."); for (auto& v : split(kv[1], ',')) { var[kv[0]] = std::stod(v); for (auto& k : load_contours(cf, var, "@" + kv[0] + "=" + v, fo)) X.K.push_back(k); } }
    { std::string o = arg("--origin", "one"), g = arg("--guide", "contour"); if ((o != "one" && o != "sum") || (g != "contour" && g != "thermal" && g != "cuts")) die("--origin one|sum, --guide contour|thermal|cuts"); X.origin_sum = o == "sum"; }
    const bool gcuts = arg("--guide", "contour") == "cuts"; X.moduli = gcuts || has("--cut-moduli"); if (X.moduli && X.origin_sum) die("--cut-moduli and --guide cuts need --origin one");
    const bool guide = arg("--guide", "contour") != "thermal"; X.setup(); const int NK = X.K.size(); std::vector<cplx> x;

    // ---- exact enumeration
    if (has("--enumerate")) {
        const int L = (int)argd("--enumerate", 8); std::vector<cplx> tot(NK, 0.0); std::vector<double> ab(NK, 0.0), ac(NK, 0.0); cplx Z = 0; long n = 0;
        std::vector<int> z(m.nc, 0), w;
        auto visit = [&](const std::vector<int>& r) { S.root = r; S.word = w; S.full_rebuild(); X.evaluate(x); double a = std::exp(S.logAmp + S.logG + S.q() * S.lbeta); n++;
            Z += a * S.phAmp * (S.q() & 1 ? -1.0 : 1.0); for (int k = 0; k < NK; k++) { tot[k] += a * S.phAmp * x[k]; ab[k] += a * std::abs(x[k]); if (X.moduli) ac[k] += a * X.xa[k]; } };
        std::function<void(const std::vector<int>&, const std::vector<int>&)> dfs = [&](const std::vector<int>& r, const std::vector<int>& c) {
            if (c == r) visit(r);
            if ((int)w.size() == L) return;
            for (size_t t = 0; t < m.labels.size(); t++) { if (std::abs(m.amp(t, &c[0])) == 0.0) continue; auto y = c; m.apply(t, &y[0]); w.push_back(t); dfs(r, y); w.pop_back(); } };
        std::function<void(int)> gen = [&](int c) { if (c == m.nc) { if (m.same_sector(&z[0])) { auto r = z; dfs(r, r); } return; } for (int v = 0; v < m.comps[c].nval(); v++) { z[c] = v; gen(c + 1); } };
        gen(0); printf("# enumeration: %ld closed walks, at most %d hops\nEXACT Z %.12g\n", n, L, Z.real());
        for (int k = 0; k < NK; k++) printf("EXACT %s %.12g %.12g phase %.6g\n", X.K[k].name.c_str(), (tot[k] / Z).real(), (tot[k] / Z).imag(), std::abs(tot[k]) / ab[k]);
        if (X.moduli) for (int k = 0; k < NK; k++) printf("EXACT_MODULI %s %.12g %.12g\n", X.K[k].name.c_str(), ab[k] / Z.real(), ac[k] / Z.real());
        return 0;
    }

    // ---- Monte Carlo. pi(walk) = |W_thermal| (1 + sum_k mu_k |x_k|): a mixture of the thermal and the contour weights, so
    // that Z and the contour sums come from one run and pi is positive on every thermal walk. The thermal updates between two
    // visits to closed walks form a kernel that is reversible for |W_thermal|; its result is accepted with probability
    // min(1, X_new / X_old), X = 1 + sum_k mu_k |x_k|. With --guide thermal, X = 1.
    const long therm = (long)argd("--therm", 2000), prod = (long)argd("--sweeps", 20000); const int nb = (int)argd("--bins", 50), inner = (int)argd("--inner", 1);
    if (nb < 2 || prod < nb || inner < 1 || therm < 10) die("need at least two bins, one sweep per bin, --inner >= 1 and --therm >= 10");
    double qs = 0; long nc_w = 0, ns_w = 0, tr_w = 0, nup = 0; const long win = std::max(20L, therm / 400);
    for (long sw = 0; sw < therm; sw++) {                      // thermal burn-in; the worm multiplier is tuned as in upmr.cpp
        for (long k = S.q() + m.nc + 1; k > 0; k--) { bool c0 = S.closed; S.step(); nc_w += S.closed; ns_w++; tr_w += S.closed != c0; }
        if (flip && S.closed && S.U() < pflip) { flip->run(1); S.full_rebuild(); }
        S.refresh_kernel(); qs += sw >= therm / 2 ? S.q() : 0;
        if (mv.worm && (sw + 1) % win == 0 && sw < therm * 4 / 5) { double f = (double)nc_w / ns_w; if (tr_w >= 4 || f > 0.5) {
            f = std::max(0.02, std::min(0.98, f)); S.lmu = std::max(std::log(1e-15), std::min(std::log(1e6), S.lmu + std::log(f / (1 - f)) / std::sqrt(1.0 + 0.02 * nup++))); S.mu = std::exp(S.lmu); S.refresh_kernel(); nc_w = ns_w = tr_w = 0; } }
    }
    while (!S.closed) S.step();
    S.refresh_kernel(); X.evaluate(x); std::vector<double> lmu(NK, 0.0); std::vector<int> r0; std::vector<int> w0; std::vector<cplx> x0; std::vector<double> xa0; long tried = 0, acc = 0, moved = 0;
    for (int k = 0; k < NK; k++) lmu[k] = -std::log((gcuts ? X.xa[k] : std::abs(x[k])) + 1.0);
    auto XX = [&](const std::vector<cplx>& y) { double a = 1; if (guide) for (int k = 0; k < NK; k++) a += std::exp(lmu[k]) * (gcuts ? X.xa[k] : std::abs(y[k])); return a; };
    double cur = XX(x);
    auto update = [&]() {
        r0 = S.root; w0 = S.word; x0 = x; xa0 = X.xa;
        const bool fl = flip && S.U() < pflip;
        if (fl) { flip->run(1); S.full_rebuild(); ftried++; }
        else for (int n = 0; n < inner; n++) do S.step(); while (!S.closed);
        tried++; if (S.root == r0 && S.word == w0) return;
        X.evaluate(x); const double nw = XX(x); moved++;
        if (nw >= cur || S.U() * cur < nw) { cur = nw; acc++; facc += fl; } else { S.root = r0; S.word = w0; S.full_rebuild(); x = x0; X.xa = xa0; }
    };
    std::vector<double> fk(NK); double f0;
    if (guide) for (int it = 0; it < 40; it++) {               // tune mu so that every contour and the thermal weight share the run
        f0 = 0; std::fill(fk.begin(), fk.end(), 0.0); const long n = std::max(5L, therm / 40);
        for (long sw = 0; sw < n; sw++) { for (long k = S.q() + m.nc + 1; k > 0; k--) { update(); f0 += 1 / cur; for (int j = 0; j < NK; j++) fk[j] += std::exp(lmu[j]) * (gcuts ? X.xa[j] : std::abs(x[j])) / cur; } S.refresh_kernel(); }
        for (int j = 0; j < NK; j++) lmu[j] += std::max(-3.0, std::min(3.0, std::log((f0 + 1e-6) / (fk[j] + 1e-6)))) / (1 + 0.1 * it);
        cur = XX(x); if (it >= 20) qs = (it == 20 ? 0 : qs) + S.q();
    }
    ftried = facc = 0;
    const long steps = std::lround(guide ? qs / 20 : 2 * qs / therm) + m.nc + 1, per = prod / nb;
    // columns: 0-1 thermal phase, 2 1/X, then re, im, abs of every contour
    const int NC = 3 + 5 * NK; /* then NK columns: sums over cuts of moduli; NK columns: squared moduli */ std::vector<std::vector<double>> bin(nb, std::vector<double>(NC, 0.0)); double qav = 0; tried = acc = moved = 0; const long ev0 = X.evals;
    std::clock_t c0 = std::clock();
    for (int b = 0; b < nb; b++) for (long sw = 0; sw < per; sw++) {
        for (long k = 0; k < steps; k++) {
            update(); auto& B = bin[b]; const double v = 1 / cur; const cplx p = S.phAmp * ((S.q() & 1) ? -v : v); B[0] += p.real(); B[1] += p.imag(); B[2] += v; qav += S.q();
            for (int j = 0; j < NK; j++) { cplx y = S.phAmp * x[j] * v; B[3 + 3 * j] += y.real(); B[4 + 3 * j] += y.imag(); B[5 + 3 * j] += std::abs(x[j]) * v; if (X.moduli) B[3 + 3 * NK + j] += X.xa[j] * v; B[3 + 4 * NK + j] += std::norm(x[j]) * v; }
        }
        S.refresh_kernel();
    }
    const double cpu = double(std::clock() - c0) / CLOCKS_PER_SEC;
    std::vector<double> tot(NC, 0.0); for (auto& b : bin) for (int i = 0; i < NC; i++) tot[i] += b[i];
    auto jack = [&](const std::function<double(const std::vector<double>&)>& f) { double e = f(tot), a = 0, v = 0; std::vector<double> j(nb), y(NC);
        for (int b = 0; b < nb; b++) { for (int i = 0; i < NC; i++) y[i] = tot[i] - bin[b][i]; j[b] = f(y); a += j[b] / nb; } for (double z : j) v += (z - a) * (z - a);
        return std::make_pair(e, std::sqrt(v * (nb - 1) / nb) * bin_error_factor(j.data(), nb)); };
    printf("# contour: comps=%d labels=%zu beta=%g guide=%s origin=%s moves=%s seed=%s\n", m.nc, m.labels.size(), beta, gcuts ? "cuts" : guide ? "contour" : "thermal", X.origin_sum ? "sum" : "one", ml.c_str(), arg("--seed", "1").c_str());
    printf("# columns: name  Re error  Im error  average phase |sum W| / sum |W|\n");
    { auto a = jack([](const std::vector<double>& y) { return y[0] / y[2]; }); printf("THERMAL_SIGN %.8g %.2g\n", a.first, a.second); }
    for (int k = 0; k < NK; k++) {
        const int i = 3 + 3 * k; auto a = jack([i](const std::vector<double>& y) { return y[i] / y[0]; }), b = jack([i](const std::vector<double>& y) { return y[i + 1] / y[0]; }), p = jack([i](const std::vector<double>& y) { return std::hypot(y[i], y[i + 1]) / y[i + 2]; });
        printf("RESULT %s %.10g %.3g %.10g %.3g phase %.4g %.2g\n", X.K[k].name.c_str(), a.first, a.second, b.first, b.second, p.first, p.second);
    }
    // sums of moduli in units of Z: of the sums over cuts (one term per walk), and of the single terms (one per walk and cuts)
    for (int k = 0; k < NK; k++) { const int i = 5 + 3 * k, c = 3 + 3 * NK + k; auto a = jack([i](const std::vector<double>& y) { return y[i] / y[0]; });
        printf("MODULI %s %.8g %.2g", X.K[k].name.c_str(), a.first, a.second);
        if (X.moduli) { auto b = jack([c](const std::vector<double>& y) { return y[c] / y[0]; }); printf(" %.8g %.2g", b.first, b.second); }
        printf("\n"); }
    // second moment of the estimator under thermal sampling, <|x|^2>; its root sets the noise of --guide thermal
    for (int k = 0; k < NK; k++) { const int i = 3 + 4 * NK + k; auto a = jack([i](const std::vector<double>& y) { return y[i] / y[0]; }); printf("SECOND_MOMENT %s %.8g %.2g\n", X.K[k].name.c_str(), a.first, a.second); }
    printf("# steps_per_sweep %ld  <q> %.2f  changed %.3f  accepted %.3f  thermal share %.3f  cpu_s %.2f  evaluations %ld  us_per_step %.2f\n", steps, qav / tried, (double)moved / tried, (double)acc / std::max(1L, moved), tot[2] / tried, cpu, X.evals - ev0, 1e6 * cpu / tried);
    if (flip) { printf("# flip proposals %ld accepted %.3f\n", ftried, (double)facc / std::max(1L, ftried)); flip->report(); }
    return 0;
}
