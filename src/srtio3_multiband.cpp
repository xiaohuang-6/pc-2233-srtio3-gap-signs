// Zero-dependency ISO C++17 numerical & cross-check engine for PC-2233:
// Relative gap signs (s+ vs frustrated s-) and TRSB (s+is) in multi-band SrTiO3.
// Compile: g++ -O2 -std=c++17 -Wall -Wextra -Wpedantic -Werror src/srtio3_multiband.cpp -o srtio3_multiband

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace fs = std::filesystem;
using cd = std::complex<double>;

static constexpr double PI = 3.141592653589793238462643383279502884;
// Physical constants (SI/eV exact 2018 redefinition or CODATA-consistent values for conversion)
static constexpr double A_LAT_M = 3.90e-10;                 // 3.90 Angstrom (arXiv:2607.18757 App. A)
static constexpr double V_CELL_CM3 = 5.9319e-23;            // (3.90e-8 cm)^3
static constexpr double E2_4PIEPS0_EV_M = 1.439964547842567e-9; // e^2/(4 pi eps_0) in eV*m
static constexpr double EPS_INF_GW = 6.16;                  // arXiv:2607.18757 Sec. II.A
static constexpr double EPS_0_GW = 2.3e4;                   // arXiv:2607.18757 Sec. II.A
static constexpr double W_TO_GW[3] = {1.24, 22.39, 73.24};  // meV
static constexpr double W_LO_GW[3] = {21.80, 55.72, 102.14}; // meV

// Tight-binding parameters (meV) from arXiv:1912.01509v2 Table I(b)
static constexpr double TB_T1 = 615.0;
static constexpr double TB_T2 = 35.0;
static constexpr double TB_XI = 19.3;
static constexpr double TB_DELTA = -2.2;
// Bottom of band 1 at Gamma is TB_DELTA - TB_XI/2 = -11.85 meV.
// We measure chemical potential mu_rel from the bottom of band 1 (mu_rel = 0 at n = 0).
static constexpr double E_SHIFT = -(TB_DELTA - 0.5 * TB_XI); // +11.85 meV

// Deterministic SplitMix64 PRNG
struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}
    uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double next_u01() {
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    double next_uniform(double lo, double hi) {
        return lo + (hi - lo) * next_u01();
    }
    double next_normal() {
        double u1 = std::max(next_u01(), 1e-15);
        double u2 = next_u01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

// Generic real symmetric Jacobi eigensolver (sorted ascending)
static void jacobi_sym(int n, std::vector<double> A, std::vector<double>& evals,
                       std::vector<double>& evecs, int max_sweeps = 80) {
    evecs.assign(static_cast<size_t>(n) * n, 0.0);
    for (int i = 0; i < n; ++i) evecs[i * n + i] = 1.0;

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double off_norm = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                off_norm += A[p * n + q] * A[p * n + q];
        if (off_norm < 1e-28) break;

        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p * n + q];
                if (std::abs(apq) < 1e-16) continue;
                double app = A[p * n + p];
                double aqq = A[q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0)
                               ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                               : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;
                A[p * n + p] = app - t * apq;
                A[q * n + q] = aqq + t * apq;
                A[p * n + q] = 0.0;
                A[q * n + p] = 0.0;
                for (int r = 0; r < n; ++r) {
                    if (r == p || r == q) continue;
                    double arp = A[r * n + p];
                    double arq = A[r * n + q];
                    A[r * n + p] = c * arp - s * arq;
                    A[p * n + r] = A[r * n + p];
                    A[r * n + q] = s * arp + c * arq;
                    A[q * n + r] = A[r * n + q];
                }
                for (int r = 0; r < n; ++r) {
                    double vrp = evecs[r * n + p];
                    double vrq = evecs[r * n + q];
                    evecs[r * n + p] = c * vrp - s * vrq;
                    evecs[r * n + q] = s * vrp + c * vrq;
                }
            }
        }
    }

    evals.resize(n);
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) {
        evals[i] = A[i * n + i];
        order[i] = i;
    }
    std::sort(order.begin(), order.end(), [&](int a, int b) { return evals[a] < evals[b]; });
    std::vector<double> ev_sorted(n), vec_sorted(static_cast<size_t>(n) * n);
    for (int j = 0; j < n; ++j) {
        ev_sorted[j] = evals[order[j]];
        for (int i = 0; i < n; ++i) vec_sorted[i * n + j] = evecs[i * n + order[j]];
    }
    evals.swap(ev_sorted);
    evecs.swap(vec_sorted);
}

// 3x3 Hermitian eigensolver via 6x6 real symmetric embedding (exact, rock-solid, zero complex pivot bugs)
// Actually even simpler: for 3x3 H_+(k), note H_+(k) has entries:
// [e0, -i*xi/2, xi/2; +i*xi/2, e1, +i*xi/2; xi/2, -i*xi/2, e2]
// Apply diagonal unitary D = diag(1, i, 1):
// D^+ H_+ D = [e0, +xi/2, +xi/2; +xi/2, e1, -xi/2; +xi/2, -xi/2, e2] — PURELY REAL SYMMETRIC!!
// Let's verify: (0,1): (-i*xi/2)*i = +xi/2; (1,2): (-i)*(i*xi/2)*1 = +xi/2? Wait:
// D^+_{11} = -i, so (1,2): (-i)*(+i*xi/2)*1 = +xi/2; (0,2): 1*(xi/2)*1 = +xi/2; (2,1): 1*(-i*xi/2)*i = +xi/2!
// YES! ALL OFF-DIAGONALS ARE +xi/2! Let's verify D = diag(1, i, 1):
// D^+ H_+ D:
// (0,1) = 1 * (-i*a) * i = +a
// (1,0) = (-i) * (i*a) * 1 = +a
// (0,2) = 1 * a * 1 = +a
// (2,0) = 1 * a * 1 = +a
// (1,2) = (-i) * (i*a) * 1 = +a
// (2,1) = 1 * (-i*a) * i = +a
// WHOA!! D^+ H_+(k) D is REAL SYMMETRIC with all off-diagonals equal to +xi/2!
struct BandState3 {
    double evals[3];
    cd u[3][3]; // u[band][orb], orb in (yz,dn; xz,dn; xy,up)
};

static BandState3 solve_hp(double kx, double ky, double kz) {
    double sx = std::sin(0.5 * kx), sy = std::sin(0.5 * ky), sz = std::sin(0.5 * kz);
    double s2x = sx * sx, s2y = sy * sy, s2z = sz * sz;
    double e0 = E_SHIFT + 4.0 * TB_T1 * (s2y + s2z) + 4.0 * TB_T2 * s2x + TB_DELTA;
    double e1 = E_SHIFT + 4.0 * TB_T1 * (s2x + s2z) + 4.0 * TB_T2 * s2y + TB_DELTA;
    double e2 = E_SHIFT + 4.0 * TB_T1 * (s2x + s2y) + 4.0 * TB_T2 * s2z - 2.0 * TB_DELTA;
    double a = 0.5 * TB_XI;

    std::vector<double> R = {e0, a, a, a, e1, a, a, a, e2};
    std::vector<double> ev, vec;
    jacobi_sym(3, R, ev, vec, 60);

    BandState3 bs;
    for (int j = 0; j < 3; ++j) {
        bs.evals[j] = ev[j];
        // Map back by D = diag(1, i, 1)
        bs.u[j][0] = cd(vec[0 * 3 + j], 0.0);
        bs.u[j][1] = cd(0.0, vec[1 * 3 + j]);
        bs.u[j][2] = cd(vec[2 * 3 + j], 0.0);
    }
    return bs;
}

// Finite-difference energy gradient for exact Fermi-surface Jacobian
static std::array<double, 3> band_grad(int band, double kx, double ky, double kz) {
    const double h = 1e-6;
    double gx = (solve_hp(kx + h, ky, kz).evals[band] - solve_hp(kx - h, ky, kz).evals[band]) / (2.0 * h);
    double gy = (solve_hp(kx, ky + h, kz).evals[band] - solve_hp(kx, ky - h, kz).evals[band]) / (2.0 * h);
    double gz = (solve_hp(kx, ky, kz + h).evals[band] - solve_hp(kx, ky, kz - h).evals[band]) / (2.0 * h);
    return {gx, gy, gz};
}

// Exact 2x2 complex matrix helpers for Module A
using Mat2 = std::array<std::array<cd, 2>, 2>;

static Mat2 mat2_mul(const Mat2& A, const Mat2& B) {
    Mat2 C{};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j];
    return C;
}

static Mat2 mat2_dag(const Mat2& A) {
    return {{{std::conj(A[0][0]), std::conj(A[1][0])},
             {std::conj(A[0][1]), std::conj(A[1][1])}}};
}

static Mat2 mat2_conj(const Mat2& A) {
    return {{{std::conj(A[0][0]), std::conj(A[0][1])},
             {std::conj(A[1][0]), std::conj(A[1][1])}}};
}

static Mat2 mat2_T(const Mat2& A) {
    return {{{A[0][0], A[1][0]}, {A[0][1], A[1][1]}}};
}

static cd mat2_tr(const Mat2& A) { return A[0][0] + A[1][1]; }

static Mat2 rand_unitary2(SplitMix64& rng) {
    // Haar-random U(2) via normalized complex Gaussian + Gram-Schmidt + random phase
    cd z0(rng.next_normal(), rng.next_normal());
    cd z1(rng.next_normal(), rng.next_normal());
    double n0 = std::sqrt(std::norm(z0) + std::norm(z1));
    z0 /= n0;
    z1 /= n0;
    double phi = rng.next_uniform(0.0, 2.0 * PI);
    cd ph = std::polar(1.0, phi);
    cd w0 = -std::conj(z1) * ph;
    cd w1 = std::conj(z0) * ph;
    return {{{z0, w0}, {z1, w1}}};
}

static void run_module_a(const fs::path& out_dir) {
    SplitMix64 rng(2026223301ULL);
    const int n_trials = 2000;
    double max_err_u1 = 0.0;
    double max_err_u2 = 0.0;
    double max_err_tr_id = 0.0;
    double max_err_prod = 0.0;

    // Challenge #4754 explicit counterexample: three positive d_j = (1, 1, 1)
    const double th2_list[3] = {0.0, 0.5 * PI, 0.25 * PI};
    std::ostringstream c4754_json;
    c4754_json << "[";
    for (int m = 0; m < 3; ++m) {
        cd t0(0.0, 1.0); // arbitrary baseline sewing phase
        cd d_true[3] = {1.0, 1.0, 1.0};
        cd th[3] = {std::polar(1.0, 0.0), std::polar(1.0, th2_list[m]), std::polar(1.0, 0.0)};
        cd delta_bare[3], t_new[3], d_rec[3];
        for (int j = 0; j < 3; ++j) {
            delta_bare[j] = d_true[j] * t0 * std::conj(th[j] * th[j]);
            t_new[j] = t0 * std::conj(th[j] * th[j]);
            d_rec[j] = delta_bare[j] / t_new[j];
            max_err_u1 = std::max(max_err_u1, std::abs(d_rec[j] - d_true[j]));
        }
        cd bare_ratio = (delta_bare[1] / t0) * std::conj(delta_bare[0] / t0);
        if (m > 0) c4754_json << ",";
        c4754_json << "{\"theta2\":" << std::setprecision(16) << th2_list[m]
                   << ",\"bare_d2_over_t0_re\":" << (delta_bare[1] / t0).real()
                   << ",\"bare_d2_over_t0_im\":" << (delta_bare[1] / t0).imag()
                   << ",\"inv_d2_re\":" << d_rec[1].real()
                   << ",\"inv_d2_im\":" << d_rec[1].imag()
                   << ",\"bare_ratio_re\":" << bare_ratio.real()
                   << ",\"bare_ratio_im\":" << bare_ratio.imag() << "}";
    }
    c4754_json << "]";

    // 2000 random U(1) nondegenerate and U(2) Kramers-degenerate gauge transforms
    const Mat2 w_base = {{{0.0, -1.0}, {1.0, 0.0}}}; // p_n * (-i sigma_2) with p_n = +1
    const cd d_ref[3] = {cd(0.75, 0.15), cd(-0.42, 0.61), cd(0.53, -0.28)};
    for (int it = 0; it < n_trials; ++it) {
        // U(1) nondegenerate with independent k and -k phases
        for (int j = 0; j < 3; ++j) {
            double tk = rng.next_uniform(0.0, 2.0 * PI);
            double tmk = rng.next_uniform(0.0, 2.0 * PI);
            double tb = rng.next_uniform(0.0, 2.0 * PI);
            cd t_orig = std::polar(1.0, tb);
            cd D_orig = d_ref[j] * t_orig;
            cd uk = std::polar(1.0, tk), umk = std::polar(1.0, tmk);
            // Under c_k^+ -> c_k^+ uk, c_{-k}^+ -> c_{-k}^+ umk:
            // D' = D * conj(uk) * conj(umk), t' = t * conj(uk) * conj(umk)
            cd D_new = D_orig * std::conj(uk) * std::conj(umk);
            cd t_new = t_orig * std::conj(uk) * std::conj(umk);
            max_err_u1 = std::max(max_err_u1, std::abs(D_new / t_new - d_ref[j]));
        }

        // U(2) Kramers-degenerate gauge transform at k and -k independently:
        // c_k^+ -> c_k^+ U_k, c_{-k}^+ -> c_{-k}^+ U_{-k}
        // Theta c_k^+ Theta^-1 = c_{-k}^+ w_k  =>  w'_k = U_{-k}^+ w_k U_k^*
        // H_sc = sum c_k^+ Delta_k c_{-k}^+    =>  Delta'_k = U_k^+ Delta_k U_{-k}^*  -- wait!
        // Check: c_k^+ = c'_k^+ U_k^+, c_{-k}^+ = c'_{-k}^+ U_{-k}^+
        // c_k^+ Delta_k (c_{-k}^+)^T = c'_k^+ (U_k^+ Delta_k U_{-k}^*) (c'_{-k}^+)^T
        // And Theta c'_k^+ Theta^-1 = Theta (c_k^+ U_k) Theta^-1 = c_{-k}^+ w_k U_k^* = c'_{-k}^+ (U_{-k}^+ w_k U_k^*)
        // Wait: to keep Delta and w transforming covariantly for P^+ = sum_a c_{k,a}^+ (Theta c_{k,a}^+ Theta^-1) = c_k^+ w_k^T (c_{-k}^+)^T:
        // Delta_k = d_k * w_k^T! Check:
        // U_k^+ (w_k^T) U_{-k}^* = (U_{-k}^+ w_k U_k^*)^T = (w'_k)^T!
        // So d_k = 0.5 * Tr[(w_k^T)^+ Delta_k] = 0.5 * Tr[w_k^* Delta_k] is strictly U(2) invariant!
        // Also for Delta_k = d_k * w_k^T + (d_vec . sigma) w_k^T (triplet added), Tr[w_k^* (d_vec.sigma) w_k^T] = Tr[d_vec.sigma] = 0!
        cd d_rec2[3];
        for (int j = 0; j < 3; ++j) {
            Mat2 Uk = rand_unitary2(rng);
            Mat2 Umk = rand_unitary2(rng);
            Mat2 w_k = mat2_mul(mat2_dag(rand_unitary2(rng)), w_base); // arbitrary baseline sewing matrix
            // Build Delta_k = (d_ref[j] * I + trip) * w_k^T
            double vx = rng.next_uniform(-0.5, 0.5);
            double vy = rng.next_uniform(-0.5, 0.5);
            double vz = rng.next_uniform(-0.5, 0.5);
            Mat2 sig_part = {{{vz, cd(vx, -vy)}, {cd(vx, vy), -vz}}};
            Mat2 wT = mat2_T(w_k);
            Mat2 Delta_k{};
            for (int r = 0; r < 2; ++r)
                for (int c = 0; c < 2; ++c)
                    Delta_k[r][c] = d_ref[j] * wT[r][c] +
                                    (sig_part[r][0] * wT[0][c] + sig_part[r][1] * wT[1][c]);
            Mat2 w_new = mat2_mul(mat2_mul(mat2_dag(Umk), w_k), mat2_conj(Uk));
            Mat2 D_new = mat2_mul(mat2_mul(mat2_dag(Uk), Delta_k), mat2_conj(Umk));
            d_rec2[j] = 0.5 * mat2_tr(mat2_mul(mat2_dag(mat2_T(w_new)), D_new));
            max_err_u2 = std::max(max_err_u2, std::abs(d_rec2[j] - d_ref[j]));
            // Check unitarity of w_new: w_new^+ w_new = I
            Mat2 ww = mat2_mul(mat2_dag(w_new), w_new);
            double err_unit = std::max({std::abs(ww[0][0] - 1.0), std::abs(ww[1][1] - 1.0),
                                        std::abs(ww[0][1]), std::abs(ww[1][0])});
            max_err_tr_id = std::max(max_err_tr_id, err_unit);
        }
        // Check pairwise gauge-invariant products d_i d_j^*
        for (int i = 0; i < 3; ++i)
            for (int j = i + 1; j < 3; ++j)
                max_err_prod = std::max(max_err_prod,
                                        std::abs(d_rec2[i] * std::conj(d_rec2[j]) -
                                                 d_ref[i] * std::conj(d_ref[j])));
    }

    std::ofstream ofs(out_dir / "cpp_gauge_invariance.json");
    ofs << std::setprecision(16)
        << "{\n"
        << "  \"n_trials\": " << n_trials << ",\n"
        << "  \"max_err_u1_nondegenerate\": " << max_err_u1 << ",\n"
        << "  \"max_err_u2_kramers\": " << max_err_u2 << ",\n"
        << "  \"max_err_sewing_unitarity\": " << max_err_tr_id << ",\n"
        << "  \"max_err_pairwise_products\": " << max_err_prod << ",\n"
        << "  \"challenge_4754_counterexample\": " << c4754_json.str() << "\n"
        << "}\n";
}

// Module B: Exact 6-band t2g band structure, DOS, Lifshitz transitions, and pairing projections
static constexpr int N_PAIRS15 = 15;
static int PAIR_IDX[6][6];
static std::array<std::pair<int, int>, N_PAIRS15> PAIRS15;

static void init_pairs15() {
    int cnt = 0;
    for (int a = 0; a < 6; ++a)
        for (int b = 0; b < 6; ++b)
            PAIR_IDX[a][b] = -1;
    for (int a = 0; a < 6; ++a) {
        for (int b = a + 1; b < 6; ++b) {
            PAIR_IDX[a][b] = cnt;
            PAIRS15[cnt] = {a, b};
            ++cnt;
        }
    }
}

// Build exact 15x15 Slater-Kanamori matrix in basis (yz,up)=0,(yz,dn)=1,(xz,up)=2,(xz,dn)=3,(xy,up)=4,(xy,dn)=5
static std::array<std::array<double, N_PAIRS15>, N_PAIRS15> build_kanamori15(double U, double Up,
                                                                            double JH, double Jp) {
    std::array<std::array<double, N_PAIRS15>, N_PAIRS15> H{};
    for (int col = 0; col < N_PAIRS15; ++col) {
        int a = PAIRS15[col].first, b = PAIRS15[col].second;
        int oa = a / 2, sa = a % 2, ob = b / 2, sb = b % 2;
        if (oa == ob && sa != sb) {
            H[col][col] += U;
            for (int op = 0; op < 3; ++op) {
                if (op == oa) continue;
                int row = PAIR_IDX[2 * op][2 * op + 1];
                H[row][col] += Jp;
            }
        } else if (oa != ob && sa != sb) {
            H[col][col] += Up;
            int o_u = (sa == 0) ? oa : ob;
            int o_d = (sa == 0) ? ob : oa;
            int p0 = 2 * o_d, p1 = 2 * o_u + 1;
            if (p0 > p1) std::swap(p0, p1);
            H[PAIR_IDX[p0][p1]][col] -= JH;
        } else {
            H[col][col] += Up - JH;
        }
    }
    return H;
}

// Build exact normalized pair state Phi_{j,k} in C^15 from u_{j} in idx_p = {1, 3, 4}
static std::array<cd, N_PAIRS15> build_pair_vec(const cd u[3]) {
    static constexpr int idx_p[3] = {1, 3, 4};
    static constexpr int idx_m[3] = {0, 2, 5};
    static constexpr double s_T[3] = {-1.0, -1.0, 1.0};
    std::array<cd, N_PAIRS15> phi{};
    cd v[3];
    for (int s = 0; s < 3; ++s) v[s] = s_T[s] * std::conj(u[s]);
    for (int r = 0; r < 3; ++r) {
        for (int s = 0; s < 3; ++s) {
            int a = idx_p[r], b = idx_m[s];
            cd amp = u[r] * v[s];
            if (a < b) phi[PAIR_IDX[a][b]] += amp;
            else phi[PAIR_IDX[b][a]] -= amp;
        }
    }
    return phi;
}

struct FSPoint {
    double kx, ky, kz, w;
    cd u[3];
    std::array<cd, N_PAIRS15> phi;
};

struct BandProjResult {
    double mu;
    double n_cm3[3], n_tot_cm3;
    double nu[3], nu_tot; // states / (eV * cell), including factor 2 for Kramers degeneracy
    double orb_w[3][3];   // orb_w[band][orb]
    double O_avg[3][3];   // density-density overlap
    double K_tf[3][3];    // <O_ij / (q^2 + q_TF^2)> (dimensionless a^2 units)
    double K_inf[3][3];   // <O_ij / (q^2 + q_TF_inf^2)>
    double V_hk[3][3];    // Slater-Kanamori (U=1, JH=0.2, Up=0.6, Jp=0.2)
    double V_U[3][3];     // Pure U=1
    double V_Jp[3][3];    // Pure Jp=0.2
    double q_tf_a;        // Thomas-Fermi q * a using eps_0 = 2.3e4
    double q_tf_inf_a;    // Thomas-Fermi q * a using eps_inf = 6.16
    double hk_rowsum_err;
    double hk_max_imag;
};

static std::vector<FSPoint> sample_fs(int band, double mu, int n_oct) {
    // Golden-spiral Fibonacci points strictly inside the positive octant (x,y,z > 0)
    // Using D_{4h} octant symmetry (8x factor for density/DOS).
    // Wait: full octant has solid angle pi/2. Generate ~n_oct points evenly on octant of S^2.
    std::vector<FSPoint> pts;
    const double gr = 0.5 * (1.0 + std::sqrt(5.0));
    const double d_omega = (0.5 * PI) / static_cast<double>(n_oct);
    const double k_hi_max = 0.65 * PI;

    for (int m = 0; m < n_oct; ++m) {
        double z = (static_cast<double>(m) + 0.5) / static_cast<double>(n_oct); // (0,1)
        double r_xy = std::sqrt(std::max(0.0, 1.0 - z * z));
        double phi = 0.5 * PI * std::fmod(static_cast<double>(m) / gr, 1.0);
        double ux = r_xy * std::cos(phi);
        double uy = r_xy * std::sin(phi);
        double uz = z;

        double e0 = solve_hp(0.0, 0.0, 0.0).evals[band] - mu;
        if (e0 >= 0.0) continue; // band unoccupied
        double e1 = solve_hp(k_hi_max * ux, k_hi_max * uy, k_hi_max * uz).evals[band] - mu;
        double klo = 0.0, khi = k_hi_max;
        if (e1 < 0.0) {
            khi = 0.99 * PI;
            e1 = solve_hp(khi * ux, khi * uy, khi * uz).evals[band] - mu;
            if (e1 < 0.0) continue;
        }
        for (int it = 0; it < 52; ++it) {
            double km = 0.5 * (klo + khi);
            double em = solve_hp(km * ux, km * uy, km * uz).evals[band] - mu;
            if (em < 0.0) klo = km;
            else khi = km;
        }
        double kf = 0.5 * (klo + khi);
        double kx = kf * ux, ky = kf * uy, kz = kf * uz;
        auto g = band_grad(band, kx, ky, kz);
        double g_rad = std::abs(ux * g[0] + uy * g[1] + uz * g[2]);
        if (g_rad < 1e-12) continue;

        // Exact DOS per cell (including Kramers degeneracy 2, and 8 octants):
        // nu_j(E) = 2 * int_{BZ} d^3k/(2pi)^3 delta(E_j(k) - E)
        // With E in meV -> convert to eV^-1 cell^-1 by multiplying by 1000.0
        double w_dos = 2.0 * 8.0 * (kf * kf / g_rad) * (d_omega / (8.0 * PI * PI * PI)) * 1000.0;
        BandState3 bs = solve_hp(kx, ky, kz);
        FSPoint pt;
        pt.kx = kx; pt.ky = ky; pt.kz = kz; pt.w = w_dos;
        for (int o = 0; o < 3; ++o) pt.u[o] = bs.u[band][o];
        pt.phi = build_pair_vec(pt.u);
        pts.push_back(pt);
    }
    return pts;
}

// Compute exact carrier density n_j(mu) (cm^-3) via radial integral on octant Fibonacci rays
static void compute_density(double mu, int n_oct, double n_cm3[3]) {
    const double gr = 0.5 * (1.0 + std::sqrt(5.0));
    const double d_omega = (0.5 * PI) / static_cast<double>(n_oct);
    const double k_hi_max = 0.65 * PI;
    for (int b = 0; b < 3; ++b) {
        double e0 = solve_hp(0.0, 0.0, 0.0).evals[b] - mu;
        if (e0 >= 0.0) { n_cm3[b] = 0.0; continue; }
        double vol = 0.0;
        for (int m = 0; m < n_oct; ++m) {
            double z = (static_cast<double>(m) + 0.5) / static_cast<double>(n_oct);
            double r_xy = std::sqrt(std::max(0.0, 1.0 - z * z));
            double phi = 0.5 * PI * std::fmod(static_cast<double>(m) / gr, 1.0);
            double ux = r_xy * std::cos(phi), uy = r_xy * std::sin(phi), uz = z;
            double klo = 0.0, khi = k_hi_max;
            if (solve_hp(khi * ux, khi * uy, khi * uz).evals[b] - mu < 0.0) khi = 0.99 * PI;
            for (int it = 0; it < 44; ++it) {
                double km = 0.5 * (klo + khi);
                if (solve_hp(km * ux, km * uy, km * uz).evals[b] - mu < 0.0) klo = km;
                else khi = km;
            }
            double kf = 0.5 * (klo + khi);
            vol += (kf * kf * kf / 3.0) * d_omega;
        }
        // 8 octants, spin/Kramers factor 2, divide by (2pi)^3 => electrons/cell
        double n_cell = 2.0 * 8.0 * vol / (8.0 * PI * PI * PI);
        n_cm3[b] = n_cell / V_CELL_CM3;
    }
}

// Evaluate overlap averaged over all 8 octant sign flips of k' relative to k!
// Note: under reflection k_a -> -k_a, H_+(k) is invariant (depends on sin^2(k_a/2)),
// so |u_j(k)| is unchanged under k_a -> -k_a, while |k - k'|^2 changes across the 8 octants!
// Exact check: H_+(k) = diag(eps(k)) + H_xi + H_Delta depends ONLY on (kx^2, ky^2, kz^2)!
static double overlap_k_kp(const cd ui[3], const cd uj[3]) {
    cd s = std::conj(ui[0]) * uj[0] + std::conj(ui[1]) * uj[1] + std::conj(ui[2]) * uj[2];
    return std::norm(s);
}

static cd quad_form(const std::array<cd, N_PAIRS15>& p1,
                    const std::array<std::array<double, N_PAIRS15>, N_PAIRS15>& H,
                    const std::array<cd, N_PAIRS15>& p2) {
    cd acc(0.0, 0.0);
    for (int r = 0; r < N_PAIRS15; ++r) {
        cd row_sum(0.0, 0.0);
        for (int c = 0; c < N_PAIRS15; ++c) {
            if (H[r][c] != 0.0) row_sum += H[r][c] * p2[c];
        }
        acc += std::conj(p1[r]) * row_sum;
    }
    return acc;
}

static std::vector<BandProjResult> run_module_b(const fs::path& out_dir,
                                                double& mu_c1, double& mu_c2,
                                                double& n_c1, double& n_c2,
                                                double& dos_fd_max_rel_err,
                                                double& k_to_0_interband_q2_ratio) {
    auto H_hk = build_kanamori15(1.0, 0.6, 0.2, 0.2);
    auto H_U  = build_kanamori15(1.0, 0.0, 0.0, 0.0);
    auto H_Jp = build_kanamori15(0.0, 0.0, 0.0, 0.2);

    // Exact Gamma-point Lifshitz thresholds relative to Band 1 bottom
    BandState3 g0 = solve_hp(0.0, 0.0, 0.0);
    mu_c1 = g0.evals[1];
    mu_c2 = g0.evals[2];
    double tmp1[3], tmp2[3];
    compute_density(mu_c1, 400, tmp1);
    compute_density(mu_c2, 400, tmp2);
    n_c1 = tmp1[0] + tmp1[1] + tmp1[2];
    n_c2 = tmp2[0] + tmp2[1] + tmp2[2];

    // Check q -> 0 scaling of O_12(k, k+q) / q^2 at generic k0 = (0.15, 0.22, 0.31)
    BandState3 bk0 = solve_hp(0.15, 0.22, 0.31);
    double r1 = overlap_k_kp(bk0.u[0], solve_hp(0.15 + 1e-3, 0.22, 0.31).u[1]) / 1e-6;
    double r2 = overlap_k_kp(bk0.u[0], solve_hp(0.15 + 1e-4, 0.22, 0.31).u[1]) / 1e-8;
    k_to_0_interband_q2_ratio = std::abs(r1 - r2) / std::max(r2, 1e-30);

    // Chemical potential sweep covering 1-band, 2-band, and 3-band regimes
    const std::vector<double> mu_grid = {
        2.0, 3.5, 4.5, 6.0, 10.0, 15.0, 22.0, 29.0,
        32.5, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 70.0
    };
    const int n_oct_dos = 320;
    const int n_oct_fs  = 96; // 96^2 * 8 octants = 73,728 pairs per (i,j) sheet pair

    std::ofstream fb(out_dir / "cpp_t2g_bands.csv");
    fb << std::setprecision(10)
       << "mu_meV,n1_cm3,n2_cm3,n3_cm3,ntot_cm3,nu1_eV_cell,nu2_eV_cell,nu3_eV_cell,nutot_eV_cell,"
       << "w1_yz,w1_xz,w1_xy,w2_yz,w2_xz,w2_xy,w3_yz,w3_xz,w3_xy,qTF_eps0_a,qTF_epsinf_a\n";

    std::ofstream fp(out_dir / "cpp_t2g_projections.csv");
    fp << std::setprecision(10)
       << "mu_meV,ntot_cm3,i,j,O_ij,K_TF_eps0,K_TF_epsinf,V_HK_ij,V_U_ij,V_Jp_ij\n";

    std::vector<BandProjResult> results;
    dos_fd_max_rel_err = 0.0;

    for (double mu : mu_grid) {
        BandProjResult res{};
        res.mu = mu;
        compute_density(mu, n_oct_dos, res.n_cm3);
        res.n_tot_cm3 = res.n_cm3[0] + res.n_cm3[1] + res.n_cm3[2];

        // Exact Fermi-surface samples
        std::vector<FSPoint> fsp[3];
        for (int b = 0; b < 3; ++b) {
            fsp[b] = sample_fs(b, mu, n_oct_dos);
            double sum_w = 0.0;
            for (const auto& p : fsp[b]) {
                sum_w += p.w;
                for (int o = 0; o < 3; ++o) res.orb_w[b][o] += p.w * std::norm(p.u[o]);
            }
            res.nu[b] = sum_w;
            if (sum_w > 0.0) {
                for (int o = 0; o < 3; ++o) res.orb_w[b][o] /= sum_w;
            }
        }
        res.nu_tot = res.nu[0] + res.nu[1] + res.nu[2];

        // Cross-check DOS against finite difference dn/dmu at mu = 40 meV
        if (std::abs(mu - 40.0) < 1e-9) {
            double np[3], nm[3];
            compute_density(mu + 0.05, n_oct_dos, np);
            compute_density(mu - 0.05, n_oct_dos, nm);
            for (int b = 0; b < 3; ++b) {
                double nu_fd = ((np[b] - nm[b]) * V_CELL_CM3) / (0.10e-3);
                double rel = std::abs(res.nu[b] - nu_fd) / std::max(nu_fd, 1e-12);
                dos_fd_max_rel_err = std::max(dos_fd_max_rel_err, rel);
            }
        }

        // Thomas-Fermi screening wavevector q_TF * a = a * sqrt(4 pi e^2 nu_tot / (eps V_cell))
        double nu_SI = res.nu_tot / (A_LAT_M * A_LAT_M * A_LAT_M); // eV^-1 m^-3
        res.q_tf_a = A_LAT_M * std::sqrt(4.0 * PI * E2_4PIEPS0_EV_M * nu_SI / EPS_0_GW);
        res.q_tf_inf_a = A_LAT_M * std::sqrt(4.0 * PI * E2_4PIEPS0_EV_M * nu_SI / EPS_INF_GW);

        fb << mu << "," << res.n_cm3[0] << "," << res.n_cm3[1] << "," << res.n_cm3[2] << ","
           << res.n_tot_cm3 << "," << res.nu[0] << "," << res.nu[1] << "," << res.nu[2] << ","
           << res.nu_tot;
        for (int b = 0; b < 3; ++b)
            for (int o = 0; o < 3; ++o)
                fb << "," << res.orb_w[b][o];
        fb << "," << res.q_tf_a << "," << res.q_tf_inf_a << "\n";

        // Pairing projections in 3-band regime (also evaluate occupied pairs in 1,2-band regimes)
        std::vector<FSPoint> fsc[3];
        double sum_wc[3] = {0.0, 0.0, 0.0};
        for (int b = 0; b < 3; ++b) {
            fsc[b] = sample_fs(b, mu, n_oct_fs);
            for (const auto& p : fsc[b]) sum_wc[b] += p.w;
        }

        double q2_tf = res.q_tf_a * res.q_tf_a;
        double q2_inf = res.q_tf_inf_a * res.q_tf_inf_a;
        static const double sgn[8][3] = {
            {1, 1, 1}, {1, 1, -1}, {1, -1, 1}, {1, -1, -1},
            {-1, 1, 1}, {-1, 1, -1}, {-1, -1, 1}, {-1, -1, -1}
        };

        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                if (sum_wc[i] <= 0.0 || sum_wc[j] <= 0.0) continue;
                double acc_O = 0.0, acc_Ktf = 0.0, acc_Kinf = 0.0;
                double acc_hk = 0.0, acc_U = 0.0, acc_Jp = 0.0;
                double norm_ij = sum_wc[i] * sum_wc[j];
                for (const auto& pi : fsc[i]) {
                    for (const auto& pj : fsc[j]) {
                        double wij = pi.w * pj.w;
                        double Oij = overlap_k_kp(pi.u, pj.u);
                        acc_O += wij * Oij;
                        // Average 1/(q^2 + qTF^2) over all 8 relative octant signs (exact D_{4h} average!)
                        double inv_tf = 0.0, inv_inf = 0.0;
                        for (int s = 0; s < 8; ++s) {
                            double dx = pi.kx - sgn[s][0] * pj.kx;
                            double dy = pi.ky - sgn[s][1] * pj.ky;
                            double dz = pi.kz - sgn[s][2] * pj.kz;
                            double q2 = dx * dx + dy * dy + dz * dz;
                            inv_tf += 1.0 / (q2 + q2_tf);
                            inv_inf += 1.0 / (q2 + q2_inf);
                        }
                        acc_Ktf  += wij * Oij * (inv_tf / 8.0);
                        acc_Kinf += wij * Oij * (inv_inf / 8.0);

                        cd vh = quad_form(pi.phi, H_hk, pj.phi);
                        cd vu = quad_form(pi.phi, H_U, pj.phi);
                        cd vj = quad_form(pi.phi, H_Jp, pj.phi);
                        res.hk_max_imag = std::max(res.hk_max_imag, std::abs(vh.imag()));
                        acc_hk += wij * vh.real();
                        acc_U  += wij * vu.real();
                        acc_Jp += wij * vj.real();
                    }
                }
                res.O_avg[i][j] = acc_O / norm_ij;
                res.K_tf[i][j]  = acc_Ktf / norm_ij;
                res.K_inf[i][j] = acc_Kinf / norm_ij;
                res.V_hk[i][j]  = acc_hk / norm_ij;
                res.V_U[i][j]   = acc_U / norm_ij;
                res.V_Jp[i][j]  = acc_Jp / norm_ij;

                fp << mu << "," << res.n_tot_cm3 << "," << (i + 1) << "," << (j + 1) << ","
                   << res.O_avg[i][j] << "," << res.K_tf[i][j] << "," << res.K_inf[i][j] << ","
                   << res.V_hk[i][j] << "," << res.V_U[i][j] << "," << res.V_Jp[i][j] << "\n";
            }
        }
        // Check exact fixed-(k1,k2) Kanamori row-sum identity sum_j V_HK(k1, k2)[i,j] == U + 2 J_H = 1.4
        // using ALL THREE eigenstates of H_+(k2) at the SAME wavevector k2!
        if (sum_wc[0] > 0.0 && sum_wc[1] > 0.0 && sum_wc[2] > 0.0) {
            size_t n0 = fsc[0].size();
            size_t m_max = std::min(n0, static_cast<size_t>(10));
            for (size_t idx = 0; idx < m_max; ++idx) {
                size_t idx2 = (idx * 7 + 3) % n0;
                BandState3 b1 = solve_hp(fsc[0][idx].kx, fsc[0][idx].ky, fsc[0][idx].kz);
                BandState3 b2 = solve_hp(fsc[0][idx2].kx, fsc[0][idx2].ky, fsc[0][idx2].kz);
                std::array<cd, N_PAIRS15> p1[3], p2[3];
                for (int b = 0; b < 3; ++b) {
                    p1[b] = build_pair_vec(b1.u[b]);
                    p2[b] = build_pair_vec(b2.u[b]);
                }
                for (int i = 0; i < 3; ++i) {
                    double rsum = 0.0;
                    for (int j = 0; j < 3; ++j)
                        rsum += quad_form(p1[i], H_hk, p2[j]).real();
                    res.hk_rowsum_err = std::max(res.hk_rowsum_err, std::abs(rsum - 1.4));
                }
            }
        }
        results.push_back(res);
    }
    return results;
}

// Module C: Exact 3-band nonlinear BCS solver, TRSB (s+is) boundary, and suppression dichotomy
static constexpr int GL_N = 48;
static double GL_X[GL_N], GL_W[GL_N];

static void init_gl48() {
    // Compute Gauss-Legendre nodes/weights on [0, 1] via Newton's method
    const int n = GL_N;
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 20; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        GL_X[i] = 0.5 * (1.0 - z);
        GL_W[i] = 0.5 * w;
        GL_X[n - 1 - i] = 0.5 * (1.0 + z);
        GL_W[n - 1 - i] = 0.5 * w;
    }
}

// Compute I(gap, T, Lambda) = int_0^Lambda dxi tanh(E/(2T)) / E  (exact factor matches ln(2 e^gamma Lambda/(pi T))!)
// Using sinh-like substitution xi = Lambda * t^3 concentrates quadrature nodes near xi = 0!
static double bcs_I(double gap, double T, double Lam) {
    double acc = 0.0;
    for (int k = 0; k < GL_N; ++k) {
        double t = GL_X[k];
        double xi = Lam * t * t * t;
        double jac = 3.0 * Lam * t * t;
        double E = std::sqrt(xi * xi + gap * gap);
        double arg = 0.5 * E / T;
        double th = (arg > 30.0) ? 1.0 : std::tanh(arg);
        acc += GL_W[k] * jac * (th / E);
    }
    return acc;
}

static double bcs_kin(double gap, double T, double Lam) {
    // -2 T int_{-Lam}^{Lam} ln(cosh(E/(2T))/cosh(|xi|/(2T))) dxi
    // = -4 T int_0^Lam ln(cosh(E/(2T))/cosh(xi/(2T))) dxi
    // Numerically stable: ln(cosh(x)) = x - ln(2) + log1p(exp(-2x))
    double acc = 0.0;
    for (int k = 0; k < GL_N; ++k) {
        double t = GL_X[k];
        double xi = Lam * t * t * t;
        double jac = 3.0 * Lam * t * t;
        double E = std::sqrt(xi * xi + gap * gap);
        double ae = 0.5 * E / T, ax = 0.5 * xi / T;
        double le = (ae > 35.0) ? ae : (ae + std::log1p(std::exp(-2.0 * ae)));
        double lx = (ax > 35.0) ? ax : (ax + std::log1p(std::exp(-2.0 * ax)));
        acc += GL_W[k] * jac * (le - lx);
    }
    return -4.0 * T * acc;
}

struct NLBSol {
    double abs_d[3];
    double phi12, phi13; // phi1 = 0
    double energy;
    double res;
    int phase; // 0: s+, 1: collinear s-, 2: TRSB s+is
};

static double bcs_energy_eval(const double d[3], double phi12, double phi13, double T, double Lam,
                              const double nu[3], const double V[3][3]) {
    double Ij[3], F[3];
    double ph[3] = {0.0, phi12, phi13};
    double E = 0.0;
    for (int j = 0; j < 3; ++j) {
        Ij[j] = bcs_I(d[j], T, Lam);
        F[j] = nu[j] * d[j] * Ij[j];
        E += nu[j] * (2.0 * d[j] * d[j] * Ij[j] + bcs_kin(d[j], T, Lam));
    }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            E += V[i][j] * F[i] * F[j] * std::cos(ph[i] - ph[j]);
    return E;
}

static NLBSol solve_nonlinear_3band(double T, double Lam, const double nu[3], const double V[3][3]) {
    // Multi-start damped complex fixed-point iteration on d_i = -sum_j V_ij nu_j I_j(|d_j|, T) d_j
    // Includes 4 collinear seeds and 4 complex TRSB seeds (including (1, w, w^2) and (1, w^2, w))
    static const cd seeds[8][3] = {
        {cd(1, 0), cd(1, 0), cd(1, 0)},
        {cd(1, 0), cd(1, 0), cd(-1, 0)},
        {cd(1, 0), cd(-1, 0), cd(1, 0)},
        {cd(1, 0), cd(-1, 0), cd(-1, 0)},
        {cd(1, 0), cd(-0.5, 0.8660254), cd(-0.5, -0.8660254)},
        {cd(1, 0), cd(-0.2, 0.98), cd(-0.8, -0.6)},
        {cd(0.15, 0), cd(1, 0), cd(-1, 0.25)},
        {cd(1, 0), cd(-0.7, 0.4), cd(0.5, 0.6)}
    };
    NLBSol best{};
    best.energy = 1e300;
    for (int sd = 0; sd < 8; ++sd) {
        cd d[3];
        double scale = 1.8 * T;
        for (int j = 0; j < 3; ++j) d[j] = scale * seeds[sd][j];
        double res = 1.0;
        for (int it = 0; it < 2000; ++it) {
            double Ij[3];
            for (int j = 0; j < 3; ++j) Ij[j] = bcs_I(std::abs(d[j]), T, Lam);
            cd dn[3];
            res = 0.0;
            for (int i = 0; i < 3; ++i) {
                cd s(0.0, 0.0);
                for (int j = 0; j < 3; ++j) s += (-V[i][j] * nu[j] * Ij[j]) * d[j];
                dn[i] = s;
                res = std::max(res, std::abs(dn[i] - d[i]));
            }
            for (int i = 0; i < 3; ++i) d[i] = 0.55 * d[i] + 0.45 * dn[i];
            if (res < 1e-13) break;
        }
        // Gauge-fix d[max] to positive real axis to prevent division by tiny d[0]
        int imax = 0;
        if (std::abs(d[1]) > std::abs(d[imax])) imax = 1;
        if (std::abs(d[2]) > std::abs(d[imax])) imax = 2;
        if (std::abs(d[imax]) < 1e-12) continue;
        cd grot = std::conj(d[imax]) / std::abs(d[imax]);
        for (int j = 0; j < 3; ++j) d[j] *= grot;
        // Also normalize phi1 = 0 if |d0| > 1e-8
        double ad[3] = {std::abs(d[0]), std::abs(d[1]), std::abs(d[2])};
        double p12 = (ad[0] > 1e-8 && ad[1] > 1e-8) ? std::arg(d[1] * std::conj(d[0])) : 0.0;
        double p13 = (ad[0] > 1e-8 && ad[2] > 1e-8) ? std::arg(d[2] * std::conj(d[0])) : 0.0;
        double E = bcs_energy_eval(ad, p12, p13, T, Lam, nu, V);
        // Check strictly lower energy (prefer TRSB if genuinely lower by > 1e-14)
        if (E < best.energy - 1e-15 || (std::abs(E - best.energy) <= 1e-15 && res < best.res)) {
            best.abs_d[0] = ad[0]; best.abs_d[1] = ad[1]; best.abs_d[2] = ad[2];
            best.phi12 = p12; best.phi13 = p13; best.energy = E; best.res = res;
        }
    }
    // Classify strictly using gauge-invariant products d_i d_j^*
    cd dz[3] = {cd(best.abs_d[0], 0.0),
                std::polar(best.abs_d[1], best.phi12),
                std::polar(best.abs_d[2], best.phi13)};
    double max_im = 0.0;
    bool has_neg = false;
    double dmax = std::max({best.abs_d[0], best.abs_d[1], best.abs_d[2], 1e-15});
    for (int i = 0; i < 3; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            cd prod = dz[i] * std::conj(dz[j]) / (dmax * dmax);
            max_im = std::max(max_im, std::abs(prod.imag()));
            if (prod.real() < -1e-6) has_neg = true;
        }
    }
    if (max_im > 1e-4) best.phase = 2;      // TRSB s+is
    else if (has_neg)  best.phase = 1;      // collinear s-
    else               best.phase = 0;      // s+
    return best;
}

static double solve_tc_clean(double Lam, const double nu[3], const double V[3][3],
                             double d_out[3]) {
    // Symmetric matrix W_ij = -sqrt(nu_i nu_j) V_ij
    std::vector<double> W(9), ev, vec;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            W[i * 3 + j] = -std::sqrt(nu[i] * nu[j]) * V[i][j];
    jacobi_sym(3, W, ev, vec, 60);
    double lam_max = ev[2];
    if (lam_max <= 0.0) { d_out[0] = d_out[1] = d_out[2] = 0.0; return 0.0; }
    // Convert eigenvector to d_i = f_i / sqrt(nu_i), normalized to sum d_i^2 = 1
    double norm = 0.0;
    for (int i = 0; i < 3; ++i) {
        d_out[i] = vec[i * 3 + 2] / std::sqrt(nu[i]);
        norm += d_out[i] * d_out[i];
    }
    norm = std::sqrt(norm);
    for (int i = 0; i < 3; ++i) d_out[i] /= norm;
    if (d_out[0] < -1e-9 || (std::abs(d_out[0]) <= 1e-9 && d_out[1] < 0.0)) {
        for (int i = 0; i < 3; ++i) d_out[i] = -d_out[i];
    }
    // Exact Tc via bcs_I(0, Tc, Lam) = 1 / lam_max
    double target = 1.0 / lam_max;
    double lo = 1e-7 * Lam, hi = 2.0 * Lam;
    for (int it = 0; it < 64; ++it) {
        double mid = std::sqrt(lo * hi);
        if (bcs_I(0.0, mid, Lam) > target) lo = mid;
        else hi = mid;
    }
    return std::sqrt(lo * hi);
}

static void run_module_c(const fs::path& out_dir, const std::vector<BandProjResult>& bres,
                         double& trsb_t_over_tc_d01, double& trsb_t_over_tc_d00) {
    // Part C1: 1912.01509 Eq. (12) parameter plane (delta_13, delta_23) with v = 0.25, u = +0.025 (v/u = 10)
    const double Lam = 1.0;
    const double v = 0.25, u = 0.025;
    const double nu_eq[3] = {1.0, 1.0, 1.0};

    std::ofstream fpd(out_dir / "cpp_phase_diagram_3band.csv");
    fpd << std::setprecision(10)
        << "delta13,delta23,T_over_Tc,Tc,abs_d1,abs_d2,abs_d3,phi12_rad,phi13_rad,im_d1d2star,phase,E_cond,res\n";

    std::vector<double> dgrid;
    for (int k = -5; k <= 5; ++k) dgrid.push_back(0.05 * k);
    for (double Tfrac : {0.2, 0.5, 0.85, 0.99}) {
        for (double d23 : dgrid) {
            for (double d13 : dgrid) {
                double V[3][3] = {
                    {-v, u, u * (1.0 + d13)},
                    {u, -v, u * (1.0 + d23)},
                    {u * (1.0 + d13), u * (1.0 + d23), -v}
                };
                double dlin[3];
                double Tc = solve_tc_clean(Lam, nu_eq, V, dlin);
                NLBSol sol = solve_nonlinear_3band(Tfrac * Tc, Lam, nu_eq, V);
                cd z1(sol.abs_d[0], 0.0), z2 = std::polar(sol.abs_d[1], sol.phi12);
                double im12 = (z1 * std::conj(z2)).imag();
                fpd << d13 << "," << d23 << "," << Tfrac << "," << Tc << ","
                    << sol.abs_d[0] << "," << sol.abs_d[1] << "," << sol.abs_d[2] << ","
                    << sol.phi12 << "," << sol.phi13 << "," << im12 << ","
                    << sol.phase << "," << sol.energy << "," << sol.res << "\n";
            }
        }
    }

    // Part C2: Detailed T/Tc curves for representative frustrated s- points + realistic SrTiO3 3-band DOS!
    std::ofstream ftr(out_dir / "cpp_trsb_curves.csv");
    ftr << std::setprecision(10)
        << "case_id,T_over_Tc,abs_d1,abs_d2,abs_d3,phi12_rad,phi13_rad,im_d1d2_norm,E_cond,E_collinear,dE_trsb,phase\n";

    struct TRCase { std::string id; double nu[3]; double V[3][3]; };
    // Pick realistic DOS at mu = 40 meV from Module B
    double nu40[3] = {1.0, 0.7, 0.5};
    for (const auto& r : bres) {
        if (std::abs(r.mu - 40.0) < 1e-9) {
            nu40[0] = r.nu[0] / r.nu[0];
            nu40[1] = r.nu[1] / r.nu[0];
            nu40[2] = r.nu[2] / r.nu[0];
        }
    }
    std::vector<TRCase> cases;
    {
        TRCase c; c.id = "eq_d13_0_d23_0";
        c.nu[0] = c.nu[1] = c.nu[2] = 1.0;
        double V[3][3] = {{-v, u, u}, {u, -v, u}, {u, u, -v}};
        std::copy(&V[0][0], &V[0][0] + 9, &c.V[0][0]);
        cases.push_back(c);
    }
    {
        TRCase c; c.id = "eq_d13_0p10_d23_0p10";
        c.nu[0] = c.nu[1] = c.nu[2] = 1.0;
        double V[3][3] = {{-v, u, 1.1 * u}, {u, -v, 1.1 * u}, {1.1 * u, 1.1 * u, -v}};
        std::copy(&V[0][0], &V[0][0] + 9, &c.V[0][0]);
        cases.push_back(c);
    }
    {
        TRCase c; c.id = "eq_d13_0p02_d23_0p10";
        c.nu[0] = c.nu[1] = c.nu[2] = 1.0;
        double V[3][3] = {{-v, u, 1.02 * u}, {u, -v, 1.1 * u}, {1.02 * u, 1.1 * u, -v}};
        std::copy(&V[0][0], &V[0][0] + 9, &c.V[0][0]);
        cases.push_back(c);
    }
    {
        TRCase c; c.id = "eq_splus_u_neg";
        c.nu[0] = c.nu[1] = c.nu[2] = 1.0;
        double V[3][3] = {{-v, -u, -1.1 * u}, {-u, -v, -1.1 * u}, {-1.1 * u, -1.1 * u, -v}};
        std::copy(&V[0][0], &V[0][0] + 9, &c.V[0][0]);
        cases.push_back(c);
    }
    {
        TRCase c; c.id = "eq_unfrustrated_2rep_1att";
        c.nu[0] = c.nu[1] = c.nu[2] = 1.0;
        double V[3][3] = {{-v, u, u}, {u, -v, -u}, {u, -u, -v}};
        std::copy(&V[0][0], &V[0][0] + 9, &c.V[0][0]);
        cases.push_back(c);
    }
    {
        TRCase c; c.id = "sto40_eq_v_rep_u";
        std::copy(nu40, nu40 + 3, c.nu);
        double V[3][3] = {{-v, u, 1.08 * u}, {u, -v, 1.15 * u}, {1.08 * u, 1.15 * u, -v}};
        std::copy(&V[0][0], &V[0][0] + 9, &c.V[0][0]);
        cases.push_back(c);
    }
    {
        // High-precision check with real-DOS + Kanamori asymmetry at mu=40 meV
        TRCase c; c.id = "sto40_kanamori_asym";
        std::copy(nu40, nu40 + 3, c.nu);
        double V[3][3] = {{-v, 0.025, 0.027}, {0.025, -v, 0.030}, {0.027, 0.030, -v}};
        std::copy(&V[0][0], &V[0][0] + 9, &c.V[0][0]);
        cases.push_back(c);
    }

    trsb_t_over_tc_d01 = 0.0;
    trsb_t_over_tc_d00 = 0.0;
    for (const auto& c : cases) {
        double dlin[3];
        double Tc = solve_tc_clean(Lam, c.nu, c.V, dlin);
        for (int s = 1; s <= 49; ++s) {
            double Tfrac = 0.02 * s; // 0.02 .. 0.98
            NLBSol sol = solve_nonlinear_3band(Tfrac * Tc, Lam, c.nu, c.V);
            // Best collinear energy at same amplitudes |d_j| (4 sign patterns: +++, ++-, +-+, +--)
            double E_col = 1e300;
            static const double pats[4][2] = {{0, 0}, {0, PI}, {PI, 0}, {PI, PI}};
            for (int p = 0; p < 4; ++p)
                E_col = std::min(E_col, bcs_energy_eval(sol.abs_d, pats[p][0], pats[p][1],
                                                        Tfrac * Tc, Lam, c.nu, c.V));
            double dmax = std::max({sol.abs_d[0], sol.abs_d[1], sol.abs_d[2], 1e-15});
            cd z1(sol.abs_d[0], 0.0), z2 = std::polar(sol.abs_d[1], sol.phi12);
            double im_norm = (z1 * std::conj(z2)).imag() / (dmax * dmax);
            ftr << c.id << "," << Tfrac << "," << sol.abs_d[0] << "," << sol.abs_d[1] << ","
                << sol.abs_d[2] << "," << sol.phi12 << "," << sol.phi13 << ","
                << im_norm << "," << sol.energy << "," << E_col << ","
                << (sol.energy - E_col) << "," << sol.phase << "\n";
            if (c.id == "eq_d13_0p10_d23_0p10" && sol.phase == 2 && Tfrac > trsb_t_over_tc_d01)
                trsb_t_over_tc_d01 = Tfrac;
            if (c.id == "eq_d13_0_d23_0" && sol.phase == 2 && Tfrac > trsb_t_over_tc_d00)
                trsb_t_over_tc_d00 = Tfrac;
        }
    }

    // Part C3: Quantitative gap-suppression dichotomy (frustrated s- vs unequal-v s+)
    std::ofstream fsup(out_dir / "cpp_suppression_test.csv");
    fsup << std::setprecision(10)
         << "model,param,T_over_Tc,abs_d1,abs_d2,abs_d3,d_min_over_d_max,phase\n";
    for (double d13 : {0.0, 0.005, 0.01, 0.02, 0.05, 0.10}) {
        double V[3][3] = {{-v, u, u * (1.0 + d13)}, {u, -v, 1.1 * u}, {u * (1.0 + d13), 1.1 * u, -v}};
        double dlin[3];
        double Tc = solve_tc_clean(Lam, nu_eq, V, dlin);
        for (double Tfrac : {0.1, 0.5, 0.9, 0.98}) {
            NLBSol sol = solve_nonlinear_3band(Tfrac * Tc, Lam, nu_eq, V);
            double dmin = std::min({sol.abs_d[0], sol.abs_d[1], sol.abs_d[2]});
            double dmax = std::max({sol.abs_d[0], sol.abs_d[1], sol.abs_d[2], 1e-15});
            fsup << "frustrated_sminus," << d13 << "," << Tfrac << ","
                 << sol.abs_d[0] << "," << sol.abs_d[1] << "," << sol.abs_d[2] << ","
                 << (dmin / dmax) << "," << sol.phase << "\n";
        }
    }
    for (double v3 : {0.05, 0.10, 0.15, 0.20, 0.23, 0.25}) {
        double V[3][3] = {{-v, -u, -u}, {-u, -v, -u}, {-u, -u, -v3}};
        double dlin[3];
        double Tc = solve_tc_clean(Lam, nu_eq, V, dlin);
        for (double Tfrac : {0.1, 0.5, 0.9, 0.98}) {
            NLBSol sol = solve_nonlinear_3band(Tfrac * Tc, Lam, nu_eq, V);
            double dmin = std::min({sol.abs_d[0], sol.abs_d[1], sol.abs_d[2]});
            double dmax = std::max({sol.abs_d[0], sol.abs_d[1], sol.abs_d[2], 1e-15});
            fsup << "unequal_v_splus," << v3 << "," << Tfrac << ","
                 << sol.abs_d[0] << "," << sol.abs_d[1] << "," << sol.abs_d[2] << ","
                 << (dmin / dmax) << "," << sol.phase << "\n";
        }
    }
}

// Module D: Exact 3-band dirty SCBA (Abrikosov-Gor'kov / Trevisan PRL 2018 extended to 3 bands)
// Particle-hole-symmetric 3-band model on [W_i, Omega0] with exact 3D DOS ~ sqrt(E - E_bi)
// normalized to match Band 1,2,3 bottoms E_b = (0, mu_c1, mu_c2) from 1912.01509 Table I(b)!
static double matsubara_f_tilde(double w_t, double h_t, double W_lo, double Om, double rho_scale,
                                double eps_bot_shift) {
    // f_tilde = (1/(pi * rho0)) int_{W_lo}^{Om} dxi rho(xi) / (w_t^2 + (xi + h_t)^2)
    // In 3D with rho(xi) = rho0 * sqrt((xi - W_lo)/eps0) (for xi >= W_lo)
    // Use smooth split around xi = -h_t: substitute xi = W_lo + (Om - W_lo) * x^2 (resolves sqrt edge!),
    // actually if W_lo < 0 < Om, better split into [W_lo, 0] and [0, Om] or smooth sinh around -h_t!
    // Use Gauss-Legendre in angle theta: xi + h_t = w_t * tan(theta), exact analytic removal of Lorentzian peak!
    if (W_lo >= Om) return 0.0;
    double th_lo = std::atan((W_lo + h_t) / w_t);
    double th_hi = std::atan((Om + h_t) / w_t);
    double acc = 0.0;
    for (int k = 0; k < GL_N; ++k) {
        double th = th_lo + (th_hi - th_lo) * GL_X[k];
        double xi = w_t * std::tan(th) - h_t;
        double e_above = std::max(0.0, xi - W_lo);
        double rho_ratio = rho_scale * std::sqrt(e_above / eps_bot_shift);
        acc += GL_W[k] * rho_ratio;
    }
    return acc * (th_hi - th_lo) / (PI * w_t);
}

static bool solve_3x3_lin(double A[3][3], const double b[3], double x[3]) {
    // Gaussian elimination with partial pivoting
    double M[3][4];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) M[i][j] = A[i][j];
        M[i][3] = b[i];
    }
    for (int col = 0; col < 3; ++col) {
        int piv = col;
        for (int r = col + 1; r < 3; ++r)
            if (std::abs(M[r][col]) > std::abs(M[piv][col])) piv = r;
        if (std::abs(M[piv][col]) < 1e-18) return false;
        if (piv != col)
            for (int c = col; c < 4; ++c) std::swap(M[col][c], M[piv][c]);
        for (int r = col + 1; r < 3; ++r) {
            double f = M[r][col] / M[col][col];
            for (int c = col; c < 4; ++c) M[r][c] -= f * M[col][c];
        }
    }
    for (int r = 2; r >= 0; --r) {
        double s = M[r][3];
        for (int c = r + 1; c < 3; ++c) s -= M[r][c] * x[c];
        x[r] = s / M[r][r];
    }
    return true;
}

static double dirty_max_eig(double T, double mu, double tau_inv, double Om,
                            const double Eb[3], const double rho_scale[3],
                            const double lam[3][3], double d_vec[3]) {
    // Exact 3-band SCBA with point-like scattering rate tau_ij^-1 = tau_inv * rho_scale[j].
    // Uses explicit Matsubara sum for n < N_EXACT plus 48-pt log-GL tail integration for w > w_cut,
    // solving the full SCBA self-consistency at every quadrature point (accurate for all T > 0!).
    const double eps_ref = 25.0;
    const int N_EXACT = 160;
    double A_mat[3][3] = {};
    double tau_ij[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            tau_ij[i][j] = tau_inv * rho_scale[j];

    auto add_freq = [&](double wn, double pref) {
        double wt[3] = {wn, wn, wn};
        double ft[3] = {0.0, 0.0, 0.0};
        if (tau_inv > 0.0) {
            for (int it = 0; it < 30; ++it) {
                for (int j = 0; j < 3; ++j)
                    ft[j] = matsubara_f_tilde(wt[j], 0.0, Eb[j] - mu, Om, rho_scale[j], eps_ref);
                double maxd = 0.0;
                double wnew[3];
                for (int i = 0; i < 3; ++i) {
                    double s = wn;
                    for (int j = 0; j < 3; ++j) s += 0.5 * tau_ij[i][j] * wt[j] * ft[j];
                    wnew[i] = s;
                    maxd = std::max(maxd, std::abs(wnew[i] - wt[i]));
                }
                for (int i = 0; i < 3; ++i) wt[i] = wnew[i];
                if (maxd < 1e-11 * wn) break;
            }
        }
        for (int j = 0; j < 3; ++j)
            ft[j] = matsubara_f_tilde(wt[j], 0.0, Eb[j] - mu, Om, rho_scale[j], eps_ref);
        double Lsys[3][3];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                Lsys[i][j] = ((i == j) ? 1.0 : 0.0) - 0.5 * tau_ij[i][j] * ft[j];
        for (int col = 0; col < 3; ++col) {
            double rhs[3] = {0.0, 0.0, 0.0};
            rhs[col] = 1.0;
            double x[3] = {};
            if (solve_3x3_lin(Lsys, rhs, x)) {
                for (int i = 0; i < 3; ++i)
                    A_mat[i][col] += pref * ft[i] * x[i];
            }
        }
    };

    double w_max_tail = 40.0 * Om;
    for (int n = 0; n < N_EXACT; ++n) {
        double wn = (2 * n + 1) * PI * T;
        if (wn > w_max_tail) break;
        add_freq(wn, 2.0 * PI * T);
    }
    double w_cut = 2.0 * N_EXACT * PI * T;
    if (w_cut < w_max_tail) {
        double llo = std::log(w_cut), lhi = std::log(w_max_tail);
        for (int k = 0; k < GL_N; ++k) {
            double w = std::exp(llo + (lhi - llo) * GL_X[k]);
            // 2 pi T sum -> 2 pi * (dw / (2 pi)) = dw = w * d(ln w)
            add_freq(w, GL_W[k] * (lhi - llo) * w);
        }
    }

    // Form K = lam * A_mat (3x3 non-symmetric real matrix)
    double K[3][3] = {};
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
            for (int j = 0; j < 3; ++j)
                K[i][k] += lam[i][j] * A_mat[j][k];

    // Exact eigenvalues of 3x3 K via cubic characteristic polynomial + inverse/direct eigenvector extraction
    double tr = K[0][0] + K[1][1] + K[2][2];
    double c1 = K[0][0] * K[1][1] + K[0][0] * K[2][2] + K[1][1] * K[2][2]
              - K[0][1] * K[1][0] - K[0][2] * K[2][0] - K[1][2] * K[2][1];
    double det = K[0][0] * (K[1][1] * K[2][2] - K[1][2] * K[2][1])
               - K[0][1] * (K[1][0] * K[2][2] - K[1][2] * K[2][0])
               + K[0][2] * (K[1][0] * K[2][1] - K[1][1] * K[2][0]);
    // Depressed cubic for t = x - tr/3: t^3 + p t + q = 0
    double p = c1 - tr * tr / 3.0;
    double q = -2.0 * tr * tr * tr / 27.0 + tr * c1 / 3.0 - det;
    double disc = 0.25 * q * q + (p * p * p) / 27.0;
    double best_eig = -1e9;
    if (disc <= 1e-18) {
        double r = std::sqrt(std::max(0.0, -p / 3.0));
        double cosarg = (r > 1e-15) ? std::clamp(-0.5 * q / (r * r * r), -1.0, 1.0) : 0.0;
        double ang = std::acos(cosarg);
        for (int m = 0; m < 3; ++m) {
            double ev = tr / 3.0 + 2.0 * r * std::cos((ang + 2.0 * PI * m) / 3.0);
            best_eig = std::max(best_eig, ev);
        }
    } else {
        double s = std::sqrt(disc);
        double u1 = std::cbrt(-0.5 * q + s);
        double u2 = std::cbrt(-0.5 * q - s);
        best_eig = tr / 3.0 + u1 + u2;
    }
    // Extract eigenvector for best_eig via 2-step shifted inverse/nullspace SVD (cross product of rows of K - eig*I)
    double M[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            M[i][j] = K[i][j] - ((i == j) ? best_eig : 0.0);
    double best_v[3] = {1.0, 0.0, 0.0};
    double best_nrm = 0.0;
    const int rpairs[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    for (int k = 0; k < 3; ++k) {
        int r0 = rpairs[k][0], r1 = rpairs[k][1];
        double cx = M[r0][1] * M[r1][2] - M[r0][2] * M[r1][1];
        double cy = M[r0][2] * M[r1][0] - M[r0][0] * M[r1][2];
        double cz = M[r0][0] * M[r1][1] - M[r0][1] * M[r1][0];
        double nrm = std::sqrt(cx * cx + cy * cy + cz * cz);
        if (nrm > best_nrm) {
            best_nrm = nrm;
            best_v[0] = cx / nrm; best_v[1] = cy / nrm; best_v[2] = cz / nrm;
        }
    }
    if (best_v[0] < -1e-9 || (std::abs(best_v[0]) <= 1e-9 && best_v[1] < 0.0))
        for (int i = 0; i < 3; ++i) best_v[i] = -best_v[i];
    for (int i = 0; i < 3; ++i) d_vec[i] = best_v[i];
    return best_eig;
}

static void run_module_d(const fs::path& out_dir, double mu_c1, double mu_c2,
                         double& dirty_tc_dip_frac, int& dirty_crossover_seen) {
    const double Om = 100.0; // meV
    const double Eb[3] = {0.0, mu_c1, mu_c2};
    const double rho_scale[3] = {1.0, 1.0, 1.0};
    // Match Trevisan PRL 2018 hierarchy: lam_ii = 0.22, |lam_ij| = lam_ii / 10 = 0.022,
    // with Kanamori-like frustration asymmetry (1, 1.08, 1.15)
    const double lii = 0.20, lij = 0.020;
    double lam_rep[3][3] = {
        {lii, -lij, -1.08 * lij},
        {-lij, lii, -1.15 * lij},
        {-1.08 * lij, -1.15 * lij, lii}
    };
    double lam_att[3][3] = {
        {lii, +lij, +1.08 * lij},
        {+lij, lii, +1.15 * lij},
        {+1.08 * lij, +1.15 * lij, lii}
    };

    // Reference clean Tc at mu = 3.5 meV (1-band)
    double dtmp[3];
    auto find_tc = [&](double mu, double tau_inv, const double lam[3][3], double d_out[3]) -> double {
        double lo = 1e-4, hi = 50.0;
        if (dirty_max_eig(lo, mu, tau_inv, Om, Eb, rho_scale, lam, d_out) < 1.0) return 0.0;
        for (int it = 0; it < 36; ++it) {
            double mid = std::sqrt(lo * hi);
            if (dirty_max_eig(mid, mu, tau_inv, Om, Eb, rho_scale, lam, d_out) > 1.0) lo = mid;
            else hi = mid;
        }
        double tc = std::sqrt(lo * hi);
        dirty_max_eig(tc, mu, tau_inv, Om, Eb, rho_scale, lam, d_out);
        return tc;
    };
    double Tc0_ref = find_tc(3.5, 0.0, lam_rep, dtmp);

    std::ofstream fd(out_dir / "cpp_dirty_scba_3band.csv");
    fd << std::setprecision(10)
       << "interband_sign,tau_over_Tc0,mu_meV,n_bands,Tc_meV,Tc_over_Tc0,d1,d2,d3,phase\n";

    const std::vector<double> mu_sw = {2.0, 3.5, 4.2, 4.8, 6.0, 10.0, 20.0, 28.0, 32.5, 40.0, 55.0};
    const std::vector<double> tau_ratios = {0.0, 0.5, 2.0, 5.0, 10.0};
    dirty_tc_dip_frac = 0.0;
    dirty_crossover_seen = 0;

    for (int sgn_mode = 0; sgn_mode < 2; ++sgn_mode) {
        const char* sname = (sgn_mode == 0) ? "repulsive" : "attractive";
        const auto& lam = (sgn_mode == 0) ? lam_rep : lam_att;
        for (double tr : tau_ratios) {
            bool saw_sminus = false, saw_splus_3b = false;
            double tc_at_3p5 = 0.0, tc_at_7 = 0.0;
            for (double mu : mu_sw) {
                int nb = (mu >= mu_c2) ? 3 : ((mu >= mu_c1) ? 2 : 1);
                double dv[3] = {};
                double tc = find_tc(mu, tr * Tc0_ref, lam, dv);
                if (nb < 2) dv[1] = 0.0;
                if (nb < 3) dv[2] = 0.0;
                double nrm = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
                if (nrm > 0.0) for (int i = 0; i < 3; ++i) dv[i] /= nrm;
                bool has_neg = false;
                for (int i = 0; i < nb; ++i)
                    for (int j = i + 1; j < nb; ++j)
                        if (dv[i] * dv[j] < -1e-6) has_neg = true;
                int ph = has_neg ? 1 : 0;
                if (sgn_mode == 0 && tr == 5.0) {
                    if (nb >= 2 && ph == 1) saw_sminus = true;
                    if (nb >= 2 && ph == 0) saw_splus_3b = true;
                    if (std::abs(mu - 3.5) < 1e-6) tc_at_3p5 = tc;
                    if (std::abs(mu - 4.8) < 1e-6) tc_at_7 = tc;
                }
                fd << sname << "," << tr << "," << mu << "," << nb << ","
                   << tc << "," << (tc / Tc0_ref) << ","
                   << dv[0] << "," << dv[1] << "," << dv[2] << "," << ph << "\n";
            }
            if (sgn_mode == 0 && tr == 5.0) {
                if (saw_sminus && saw_splus_3b) dirty_crossover_seen = 1;
                if (tc_at_3p5 > 0.0) dirty_tc_dip_frac = (tc_at_7 - tc_at_3p5) / tc_at_3p5;
            }
        }
    }
}

// Companion strong-disorder sweep at fixed mu (same SCBA equations, parameters Eb, Om=100, eps_ref=25,
// lam_rep as run_module_d), sweeping tau_inv / Tc_clean(mu) with explicit SCBA fixed-point convergence tracking.
static double dirty_max_eig_conv(double T, double mu, double tau_inv, double Om,
                                 const double Eb[3], const double rho_scale[3],
                                 const double lam[3][3], double d_vec[3],
                                 double& max_scba_rel_res) {
    const double eps_ref = 25.0;
    const int N_EXACT = 160;
    double A_mat[3][3] = {};
    double tau_ij[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            tau_ij[i][j] = tau_inv * rho_scale[j];
    max_scba_rel_res = 0.0;

    auto add_freq = [&](double wn, double pref) {
        double wt[3] = {wn, wn, wn};
        double ft[3] = {0.0, 0.0, 0.0};
        if (tau_inv > 0.0) {
            double maxd = 0.0;
            for (int it = 0; it < 200; ++it) {
                for (int j = 0; j < 3; ++j)
                    ft[j] = matsubara_f_tilde(wt[j], 0.0, Eb[j] - mu, Om, rho_scale[j], eps_ref);
                maxd = 0.0;
                double wnew[3];
                for (int i = 0; i < 3; ++i) {
                    double s = wn;
                    for (int j = 0; j < 3; ++j) s += 0.5 * tau_ij[i][j] * wt[j] * ft[j];
                    wnew[i] = s;
                    maxd = std::max(maxd, std::abs(wnew[i] - wt[i]));
                }
                for (int i = 0; i < 3; ++i) wt[i] = wnew[i];
                if (maxd < 1e-11 * wn) break;
            }
            max_scba_rel_res = std::max(max_scba_rel_res, maxd / wn);
        }
        for (int j = 0; j < 3; ++j)
            ft[j] = matsubara_f_tilde(wt[j], 0.0, Eb[j] - mu, Om, rho_scale[j], eps_ref);
        double Lsys[3][3];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                Lsys[i][j] = ((i == j) ? 1.0 : 0.0) - 0.5 * tau_ij[i][j] * ft[j];
        for (int col = 0; col < 3; ++col) {
            double rhs[3] = {0.0, 0.0, 0.0};
            rhs[col] = 1.0;
            double x[3] = {};
            if (solve_3x3_lin(Lsys, rhs, x)) {
                for (int i = 0; i < 3; ++i)
                    A_mat[i][col] += pref * ft[i] * x[i];
            }
        }
    };

    double w_max_tail = 40.0 * Om;
    for (int n = 0; n < N_EXACT; ++n) {
        double wn = (2 * n + 1) * PI * T;
        if (wn > w_max_tail) break;
        add_freq(wn, 2.0 * PI * T);
    }
    double w_cut = 2.0 * N_EXACT * PI * T;
    if (w_cut < w_max_tail) {
        double llo = std::log(w_cut), lhi = std::log(w_max_tail);
        for (int k = 0; k < GL_N; ++k) {
            double w = std::exp(llo + (lhi - llo) * GL_X[k]);
            add_freq(w, GL_W[k] * (lhi - llo) * w);
        }
    }

    double K[3][3] = {};
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
            for (int j = 0; j < 3; ++j)
                K[i][k] += lam[i][j] * A_mat[j][k];

    double tr = K[0][0] + K[1][1] + K[2][2];
    double c1 = K[0][0] * K[1][1] + K[0][0] * K[2][2] + K[1][1] * K[2][2]
              - K[0][1] * K[1][0] - K[0][2] * K[2][0] - K[1][2] * K[2][1];
    double det = K[0][0] * (K[1][1] * K[2][2] - K[1][2] * K[2][1])
               - K[0][1] * (K[1][0] * K[2][2] - K[1][2] * K[2][0])
               + K[0][2] * (K[1][0] * K[2][1] - K[1][1] * K[2][0]);
    double p = c1 - tr * tr / 3.0;
    double q = -2.0 * tr * tr * tr / 27.0 + tr * c1 / 3.0 - det;
    double disc = 0.25 * q * q + (p * p * p) / 27.0;
    double best_eig = -1e9;
    if (disc <= 1e-18) {
        double r = std::sqrt(std::max(0.0, -p / 3.0));
        double cosarg = (r > 1e-15) ? std::clamp(-0.5 * q / (r * r * r), -1.0, 1.0) : 0.0;
        double ang = std::acos(cosarg);
        for (int m = 0; m < 3; ++m) {
            double ev = tr / 3.0 + 2.0 * r * std::cos((ang + 2.0 * PI * m) / 3.0);
            best_eig = std::max(best_eig, ev);
        }
    } else {
        double s = std::sqrt(disc);
        best_eig = tr / 3.0 + std::cbrt(-0.5 * q + s) + std::cbrt(-0.5 * q - s);
    }
    double M[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            M[i][j] = K[i][j] - ((i == j) ? best_eig : 0.0);
    double best_v[3] = {1.0, 0.0, 0.0};
    double best_nrm = 0.0;
    const int rpairs[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    for (int k = 0; k < 3; ++k) {
        int r0 = rpairs[k][0], r1 = rpairs[k][1];
        double cx = M[r0][1] * M[r1][2] - M[r0][2] * M[r1][1];
        double cy = M[r0][2] * M[r1][0] - M[r0][0] * M[r1][2];
        double cz = M[r0][0] * M[r1][1] - M[r0][1] * M[r1][0];
        double nrm = std::sqrt(cx * cx + cy * cy + cz * cz);
        if (nrm > best_nrm) {
            best_nrm = nrm;
            best_v[0] = cx / nrm; best_v[1] = cy / nrm; best_v[2] = cz / nrm;
        }
    }
    if (best_v[0] < -1e-9 || (std::abs(best_v[0]) <= 1e-9 && best_v[1] < 0.0))
        for (int i = 0; i < 3; ++i) best_v[i] = -best_v[i];
    for (int i = 0; i < 3; ++i) d_vec[i] = best_v[i];
    return best_eig;
}

static void run_module_d_crossover(const fs::path& out_dir, double mu_c1, double mu_c2) {
    const double Om = 100.0; // meV
    const double Eb[3] = {0.0, mu_c1, mu_c2};
    const double rho_scale[3] = {1.0, 1.0, 1.0};
    const double lii = 0.20, lij = 0.020;
    double lam_rep[3][3] = {
        {lii, -lij, -1.08 * lij},
        {-lij, lii, -1.15 * lij},
        {-1.08 * lij, -1.15 * lij, lii}
    };
    const double hi_lim = 50.0, lo_lim = 1e-4;
    auto find_tc = [&](double mu, double tau_inv, double d_out[3], double& mres) -> double {
        double lo = lo_lim, hi = hi_lim;
        if (dirty_max_eig_conv(lo, mu, tau_inv, Om, Eb, rho_scale, lam_rep, d_out, mres) < 1.0) return 0.0;
        for (int it = 0; it < 44; ++it) {
            double mid = std::sqrt(lo * hi);
            if (dirty_max_eig_conv(mid, mu, tau_inv, Om, Eb, rho_scale, lam_rep, d_out, mres) > 1.0) lo = mid;
            else hi = mid;
        }
        double tc = std::sqrt(lo * hi);
        dirty_max_eig_conv(tc, mu, tau_inv, Om, Eb, rho_scale, lam_rep, d_out, mres);
        return tc;
    };

    std::ofstream fc(out_dir / "cpp_dirty_scba_crossover.csv");
    fc << std::setprecision(10)
       << "mu_meV,n_bands,tau_over_Tc_clean,tau_inv_meV,Tc_meV,Tc_over_Tc_clean,d1,d2,d3,phase,scba_max_rel_res\n";

    struct SweepCfg { double mu; std::vector<double> ratios; };
    const std::vector<SweepCfg> cfgs = {
        {4.2,  {0.0, 1.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 2000.0}},
        {4.8,  {0.0, 1.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0}},
        {32.5, {0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0}},
        {40.0, {0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0}},
    };
    for (const auto& cfg : cfgs) {
        int nb = (cfg.mu >= mu_c2) ? 3 : ((cfg.mu >= mu_c1) ? 2 : 1);
        double d0[3] = {}, r0 = 0.0;
        double tc_clean = find_tc(cfg.mu, 0.0, d0, r0);
        for (double tr : cfg.ratios) {
            double dv[3] = {}, mres = 0.0;
            double tau_inv = tr * tc_clean;
            double tc = find_tc(cfg.mu, tau_inv, dv, mres);
            if (nb < 2) dv[1] = 0.0;
            if (nb < 3) dv[2] = 0.0;
            double nrm = std::sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2]);
            if (nrm > 0.0) for (int i = 0; i < 3; ++i) dv[i] /= nrm;
            bool has_neg = false;
            for (int i = 0; i < nb; ++i)
                for (int j = i + 1; j < nb; ++j)
                    if (dv[i] * dv[j] < -1e-6) has_neg = true;
            fc << cfg.mu << "," << nb << "," << tr << "," << tau_inv << ","
               << tc << "," << (tc / tc_clean) << ","
               << dv[0] << "," << dv[1] << "," << dv[2] << ","
               << (has_neg ? 1 : 0) << "," << mres << "\n";
        }
    }
}

// Module E: Dynamic 3-band Matsubara linearized gap equation with arXiv:2607.18757 3-mode F3(nu)
// + exact Module B t2g overlaps O_ij, K_TF_ij, and local Slater-Kanamori (U, J_H, J')!
static double F3_dielectric(double nu_meV) {
    double n2 = nu_meV * nu_meV;
    double f = 1.0;
    for (int j = 0; j < 3; ++j)
        f *= (n2 + W_TO_GW[j] * W_TO_GW[j]) / (n2 + W_LO_GW[j] * W_LO_GW[j]);
    return f;
}

static void run_module_e(const fs::path& out_dir, const std::vector<BandProjResult>& bres,
                         int& dyn_saw_splus, int& dyn_saw_sminus) {
    // Pick mu = 40 meV (3-band regime near dome peak) from Module B
    const BandProjResult* p40 = nullptr;
    for (const auto& r : bres)
        if (std::abs(r.mu - 40.0) < 1e-9) p40 = &r;
    if (!p40) return;

    // 20-point logarithmic positive Matsubara-frequency quadrature grid spanning [0.2 meV, 2000 meV]
    const int NW = 20;
    const double w_min = 0.2, w_max = 2000.0;
    double wgrid[NW], ww[NW];
    double log_lo = std::log(w_min), log_hi = std::log(w_max);
    for (int m = 0; m < NW; ++m) {
        double u = (static_cast<double>(m) + 0.5) / static_cast<double>(NW);
        double lmw = log_lo + u * (log_hi - log_lo);
        wgrid[m] = std::exp(lmw);
        ww[m] = (log_hi - log_lo) / static_cast<double>(NW); // weight for d(ln w) = dw / w!
    }
    // Note: in linearized Eliashberg with constant DOS around EF (integrated over xi):
    //   lambda * phi_i(w_m) = - sum_j sum_{m'} K_ij(w_m, w_{m'}) * sqrt(nu_i nu_j) * (dw_{m'}/w_{m'}) * phi_j(w_{m'})
    // where for even frequency phi(-w) = phi(w), symmetrized kernel is:
    //   V_eff(i, m; j, m') = 0.5 * [V(w_m - w_{m'}) + V(w_m + w_{m'})]
    // Normalized weight factor = (1/pi) * dw'/w' (since int_{-inf}^{inf} dxi / (w^2 + xi^2) = pi / w,
    // and T sum_{w_n} -> int_0^inf dw / pi, so int dw / pi * pi/w = int dw/w = int d(ln w)!
    // Check: for constant attractive V = -g on [T, Lambda], lambda = g * int_T^Lambda dw/w = g * ln(Lambda/T)!! EXACT!!)
    // Scale bare Coulomb factor: g_C = (4 pi e^2 / (eps_inf * a^3)) * a^2 = 4 pi * 1.43996 / (6.16 * 3.90) eV*cell
    const double e2_scale_eV = 4.0 * PI * (E2_4PIEPS0_EV_M / A_LAT_M) / EPS_INF_GW; // ~ 7.537 eV*cell
    // Average q-dependent factor K_TF_epsinf (from Module B, includes O_ij(k,k')!)
    // Also separate polar phonon attraction (F3(nu) - 1) <= 0 from high-freq Coulomb + short-range Kanamori!
    // V_ij(nu) = e2_scale * K_inf_ij * F3(nu) + u_HK * V_HK_ij (dimensionless after * sqrt(nu_i nu_j))
    // Exact RPA-screened three-mode kernel W_ij(nu) = (4 pi e^2 / eps_inf) * <F3(nu) O_ij / (q^2 + q_TF_inf^2 F3(nu))>
    // Precompute K_ij(q_scr^2) on a 12-point log grid spanning [q_TF_0^2, q_TF_inf^2] directly on the mu=40 FS.
    const int n_oct_e = 64;
    std::vector<FSPoint> fse[3];
    double sum_we[3] = {0.0, 0.0, 0.0};
    for (int b = 0; b < 3; ++b) {
        fse[b] = sample_fs(b, 40.0, n_oct_e);
        for (const auto& p : fse[b]) sum_we[b] += p.w;
    }
    static const double sgne[8][3] = {
        {1, 1, 1}, {1, 1, -1}, {1, -1, 1}, {1, -1, -1},
        {-1, 1, 1}, {-1, 1, -1}, {-1, -1, 1}, {-1, -1, -1}
    };
    const int NS = 12;
    double q2_lo = p40->q_tf_a * p40->q_tf_a;
    double q2_hi = p40->q_tf_inf_a * p40->q_tf_inf_a;
    double lq_lo = std::log(q2_lo), lq_hi = std::log(q2_hi);
    double K_grid[NS][3][3] = {};
    for (int s = 0; s < NS; ++s) {
        double q2_scr = std::exp(lq_lo + (lq_hi - lq_lo) * (static_cast<double>(s) / (NS - 1)));
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                double acc = 0.0;
                for (const auto& pi : fse[i]) {
                    for (const auto& pj : fse[j]) {
                        double Oij = overlap_k_kp(pi.u, pj.u);
                        double inv = 0.0;
                        for (int o = 0; o < 8; ++o) {
                            double dx = pi.kx - sgne[o][0] * pj.kx;
                            double dy = pi.ky - sgne[o][1] * pj.ky;
                            double dz = pi.kz - sgne[o][2] * pj.kz;
                            inv += 1.0 / (dx * dx + dy * dy + dz * dz + q2_scr);
                        }
                        acc += (pi.w * pj.w) * Oij * (inv / 8.0);
                    }
                }
                double val = acc / (sum_we[i] * sum_we[j]);
                K_grid[s][i][j] = val;
                K_grid[s][j][i] = val;
            }
        }
    }
    auto interp_K = [&](int i, int j, double f3) -> double {
        double q2_s = std::clamp(q2_hi * f3, q2_lo, q2_hi);
        double pos = (std::log(q2_s) - lq_lo) / (lq_hi - lq_lo) * (NS - 1);
        int idx = std::clamp(static_cast<int>(pos), 0, NS - 2);
        double frac = pos - idx;
        return std::exp((1.0 - frac) * std::log(K_grid[idx][i][j]) + frac * std::log(K_grid[idx + 1][i][j]));
    };

    const int DIM = 3 * NW;
    std::ofstream fe(out_dir / "cpp_dynamic_3mode.csv");
    fe << std::setprecision(10)
       << "u_hk_eV,JH_over_U,lambda_max,d1_low,d2_low,d3_low,d1_high,d2_high,d3_high,node1_meV,node2_meV,node3_meV,low_phase\n";

    dyn_saw_splus = 0;
    dyn_saw_sminus = 0;

    // Modes: r_use = 0.0 (pure U), 0.20 (Kanamori JH/U=0.20), -1.0 (pure interband repulsion J' test: u_hk * V_Jp)
    for (double u_hk : {0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0}) {
        for (double r_use : {0.0, 0.20}) {
            double V_loc[3][3];
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    V_loc[i][j] = (r_use == 0.0) ? (u_hk * p40->V_U[i][j]) : (u_hk * p40->V_hk[i][j]);

            std::vector<double> M(static_cast<size_t>(DIM) * DIM, 0.0);
            for (int i = 0; i < 3; ++i) {
                for (int mi = 0; mi < NW; ++mi) {
                    int row = i * NW + mi;
                    double wi = wgrid[mi];
                    for (int j = 0; j < 3; ++j) {
                        double pre = -std::sqrt(p40->nu[i] * p40->nu[j]);
                        double vij_loc = V_loc[i][j];
                        for (int mj = 0; mj < NW; ++mj) {
                            int col = j * NW + mj;
                            double wj = wgrid[mj];
                            double fm = F3_dielectric(std::abs(wi - wj));
                            double fp = F3_dielectric(wi + wj);
                            double V_pol = e2_scale_eV * 0.5 * (fm * interp_K(i, j, fm) + fp * interp_K(i, j, fp));
                            double wt = std::sqrt(ww[mi] * ww[mj]);
                            M[row * DIM + col] = pre * (V_pol + vij_loc) * wt;
                        }
                    }
                }
            }
            std::vector<double> ev, vec;
            jacobi_sym(DIM, M, ev, vec, 60);
            double lam_max = ev[DIM - 1];
            double phi[3][NW];
            for (int i = 0; i < 3; ++i) {
                for (int mi = 0; mi < NW; ++mi) {
                    int row = i * NW + mi;
                    phi[i][mi] = vec[row * DIM + (DIM - 1)] / (std::sqrt(p40->nu[i] * ww[mi]));
                }
            }
            // Normalize so largest |phi_i(w0)| = 1 and phi_imax(w0) > 0
            int imax = 0;
            for (int i = 1; i < 3; ++i)
                if (std::abs(phi[i][0]) > std::abs(phi[imax][0])) imax = i;
            double sgn_fix = (phi[imax][0] < 0.0) ? -1.0 : 1.0;
            double norm_low = std::sqrt(phi[0][0] * phi[0][0] + phi[1][0] * phi[1][0] + phi[2][0] * phi[2][0]);
            for (int i = 0; i < 3; ++i)
                for (int mi = 0; mi < NW; ++mi)
                    phi[i][mi] *= sgn_fix / std::max(norm_low, 1e-15);

            // Detect sign-reversal node (first crossing from low w)
            double node[3] = {-1.0, -1.0, -1.0};
            for (int i = 0; i < 3; ++i) {
                for (int mi = 0; mi < NW - 1; ++mi) {
                    if (phi[i][mi] * phi[i][mi + 1] < 0.0) {
                        double t = std::abs(phi[i][mi]) / (std::abs(phi[i][mi]) + std::abs(phi[i][mi + 1]));
                        node[i] = std::exp(std::log(wgrid[mi]) + t * (std::log(wgrid[mi + 1]) - std::log(wgrid[mi])));
                        break;
                    }
                }
            }
            bool has_neg = false;
            for (int i = 0; i < 3; ++i)
                for (int j = i + 1; j < 3; ++j)
                    if (phi[i][0] * phi[j][0] < -1e-4) has_neg = true;
            int low_ph = has_neg ? 1 : 0;
            if (low_ph == 0) dyn_saw_splus = 1;
            else dyn_saw_sminus = 1;

            fe << u_hk << "," << r_use << "," << lam_max << ","
               << phi[0][0] << "," << phi[1][0] << "," << phi[2][0] << ","
               << phi[0][NW - 1] << "," << phi[1][NW - 1] << "," << phi[2][NW - 1] << ","
               << node[0] << "," << node[1] << "," << node[2] << "," << low_ph << "\n";
        }
    }
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <output_dir>\n";
        return 1;
    }
    fs::path out_dir(argv[1]);
    fs::create_directories(out_dir);

    init_pairs15();
    init_gl48();

    run_module_a(out_dir);

    double mu_c1 = 0.0, mu_c2 = 0.0, n_c1 = 0.0, n_c2 = 0.0;
    double dos_fd_err = 0.0, q2_ratio = 0.0;
    auto bres = run_module_b(out_dir, mu_c1, mu_c2, n_c1, n_c2, dos_fd_err, q2_ratio);

    double trsb_d01 = 0.0, trsb_d00 = 0.0;
    run_module_c(out_dir, bres, trsb_d01, trsb_d00);

    double dirty_dip = 0.0;
    int dirty_xover = 0;
    run_module_d(out_dir, mu_c1, mu_c2, dirty_dip, dirty_xover);
    run_module_d_crossover(out_dir, mu_c1, mu_c2);

    int dyn_sp = 0, dyn_sm = 0;
    run_module_e(out_dir, bres, dyn_sp, dyn_sm);

    // Extract key mu=40 meV summary metrics
    double hk_row_err = 0.0, hk_imag = 0.0;
    double O12_40 = 0.0, Kinf_ratio_40 = 0.0, Ktf_ratio_40 = 0.0;
    double Vhk_12_40 = 0.0, Vhk_11_40 = 0.0, Vhk_13_40 = 0.0, Vhk_23_40 = 0.0;
    for (const auto& r : bres) {
        hk_row_err = std::max(hk_row_err, r.hk_rowsum_err);
        hk_imag = std::max(hk_imag, r.hk_max_imag);
        if (std::abs(r.mu - 40.0) < 1e-9) {
            O12_40 = r.O_avg[0][1];
            Kinf_ratio_40 = r.K_inf[0][1] / r.K_inf[0][0];
            Ktf_ratio_40 = r.K_tf[0][1] / r.K_tf[0][0];
            Vhk_11_40 = r.V_hk[0][0];
            Vhk_12_40 = r.V_hk[0][1];
            Vhk_13_40 = r.V_hk[0][2];
            Vhk_23_40 = r.V_hk[1][2];
        }
    }

    std::ofstream fsumm(out_dir / "cpp_summary.json");
    fsumm << std::setprecision(14)
          << "{\n"
          << "  \"mu_c1_meV\": " << mu_c1 << ",\n"
          << "  \"mu_c2_meV\": " << mu_c2 << ",\n"
          << "  \"n_c1_cm3\": " << n_c1 << ",\n"
          << "  \"n_c2_cm3\": " << n_c2 << ",\n"
          << "  \"dos_fd_max_rel_err_mu40\": " << dos_fd_err << ",\n"
          << "  \"interband_q2_scaling_rel_diff\": " << q2_ratio << ",\n"
          << "  \"hk_rowsum_max_err\": " << hk_row_err << ",\n"
          << "  \"hk_max_imag\": " << hk_imag << ",\n"
          << "  \"mu40_O12\": " << O12_40 << ",\n"
          << "  \"mu40_Kinf_12_over_11\": " << Kinf_ratio_40 << ",\n"
          << "  \"mu40_Ktf_12_over_11\": " << Ktf_ratio_40 << ",\n"
          << "  \"mu40_Vhk_11\": " << Vhk_11_40 << ",\n"
          << "  \"mu40_Vhk_12\": " << Vhk_12_40 << ",\n"
          << "  \"mu40_Vhk_13\": " << Vhk_13_40 << ",\n"
          << "  \"mu40_Vhk_23\": " << Vhk_23_40 << ",\n"
          << "  \"trsb_T_over_Tc_d00\": " << trsb_d00 << ",\n"
          << "  \"trsb_T_over_Tc_d01\": " << trsb_d01 << ",\n"
          << "  \"dirty_tc_dip_frac_tau5\": " << dirty_dip << ",\n"
          << "  \"dirty_crossover_seen_tau5\": " << dirty_xover << ",\n"
          << "  \"dyn_saw_splus\": " << dyn_sp << ",\n"
          << "  \"dyn_saw_sminus\": " << dyn_sm << "\n"
          << "}\n";

    std::cout << "CPP17_ENGINE_OK mu_c1=" << mu_c1 << " mu_c2=" << mu_c2
              << " n_c1=" << n_c1 << " n_c2=" << n_c2
              << " trsb_d01=" << trsb_d01 << " dyn_sp=" << dyn_sp << " dyn_sm=" << dyn_sm << "\n";
    return 0;
}
