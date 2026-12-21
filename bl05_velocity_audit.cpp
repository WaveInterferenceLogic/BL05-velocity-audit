/**
 * @file bl05_velocity_audit.cpp
 * @brief Velocity-Stratified In-Beam Neutron Lifetime Spectroscopy and
 *        Gas-TPC Space-Charge Inversion Reference Audit Engine (v3.0.0)
 * @author Justin L. Cameron (Wave Interference Logic, Clinton, MA 01510, USA)
 * @note ORCID: 0009-0006-6335-2400 | justinlcameron@gmail.com
 *
 * Self-contained standard-library ISO C++17 implementation accompanying the
 * Physical Review C manuscript and Supplemental Material:
 *  1. Positive-sign core-regularized TPC space-charge kernel G(y; y_0, r_0),
 *     odd-symmetric vertex restoration R_sc, and Banach fixed-point ToF solver
 *  2. 200-panel composite Simpson dwell-weighted cohort harmonic integration
 *  3. Pure-loop lower-triangular Cholesky decomposition (Sigma_tot = L L^T)
 *     and forward substitution with symmetric 1/v space-charge nuisance profiling
 *  4. Born-rule Fresnel five-mode (R_T = 2.0188580e-3) and irreducible
 *     Fibonacci-prime (M_FP = {1, 2, 3, 5, 13}) Variable-Projection + 65-point
 *     bracket + safeguarded parabolic/golden-section (Brent) 1D refinement
 *  5. Embedded FIPS 180-4 / RFC 6234 bitwise SHA-256 two-tier cohort blinding
 *  6. 10,000-trial non-nested Monte Carlo frequentist threshold calibration
 *  7. 27-entry deterministic golden JSON fixture generator and parity verifier
 *
 * Strict IEEE-754 binary64 compile command:
 *   g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Wconversion -Wsign-conversion \
 *       -fno-fast-math -ffp-contract=off bl05_velocity_audit.cpp -o bl05_velocity_audit -lm
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace bl05 {

static constexpr double PI_VAL = 3.141592653589793238462643383279502884;

// ============================================================================
// 1. FIPS 180-4 / RFC 6234 Bitwise SHA-256 & Two-Tier Cohort Blinding
// ============================================================================
class SHA256 {
public:
    SHA256() { reset(); }

    void reset() {
        datalen_ = 0U;
        bitlen_ = 0ULL;
        state_[0] = 0x6a09e667U;
        state_[1] = 0xbb67ae85U;
        state_[2] = 0x3c6ef372U;
        state_[3] = 0xa54ff53aU;
        state_[4] = 0x510e527fU;
        state_[5] = 0x9b05688cU;
        state_[6] = 0x1f83d9abU;
        state_[7] = 0x5be0cd19U;
    }

    void update(const uint8_t* in, size_t len) {
        for (size_t i = 0U; i < len; ++i) {
            data_[datalen_] = in[i];
            ++datalen_;
            if (datalen_ == 64U) {
                transform();
                bitlen_ += 512ULL;
                datalen_ = 0U;
            }
        }
    }

    std::array<uint8_t, 32> finalize() {
        size_t i = datalen_;
        if (datalen_ < 56U) {
            data_[i++] = 0x80U;
            while (i < 56U) {
                data_[i++] = 0x00U;
            }
        } else {
            data_[i++] = 0x80U;
            while (i < 64U) {
                data_[i++] = 0x00U;
            }
            transform();
            std::memset(data_.data(), 0, 56U);
        }

        bitlen_ += static_cast<uint64_t>(datalen_) * 8ULL;
        for (size_t j = 0U; j < 8U; ++j) {
            const unsigned shift = static_cast<unsigned>(j * 8U);
            data_[63U - j] = static_cast<uint8_t>((bitlen_ >> shift) & 0xffULL);
        }
        transform();

        std::array<uint8_t, 32> digest{};
        for (size_t j = 0U; j < 4U; ++j) {
            const unsigned shift = static_cast<unsigned>(24U - j * 8U);
            for (size_t r = 0U; r < 8U; ++r) {
                digest[j + r * 4U] = static_cast<uint8_t>((state_[r] >> shift) & 0xffU);
            }
        }
        return digest;
    }

    static std::array<uint8_t, 32> hash_bytes(const std::string& msg) {
        SHA256 ctx;
        ctx.update(reinterpret_cast<const uint8_t*>(msg.data()), msg.size());
        return ctx.finalize();
    }

    static uint64_t leading_u64_be(const std::string& msg) {
        const auto d = hash_bytes(msg);
        uint64_t val = 0ULL;
        for (size_t i = 0U; i < 8U; ++i) {
            val = (val << 8U) | static_cast<uint64_t>(d[i]);
        }
        return val;
    }

    static std::string hex_digest(const std::string& msg) {
        const auto d = hash_bytes(msg);
        std::ostringstream oss;
        oss << std::hex << std::setfill('0');
        for (uint8_t b : d) {
            oss << std::setw(2) << static_cast<unsigned>(b);
        }
        return oss.str();
    }

private:
    std::array<uint32_t, 8> state_{};
    uint64_t bitlen_ = 0ULL;
    std::array<uint8_t, 64> data_{};
    size_t datalen_ = 0U;

    static inline uint32_t rotr(uint32_t x, unsigned n) {
        return (x >> n) | (x << (32U - n));
    }

    void transform() {
        static constexpr std::array<uint32_t, 64> k = {
            0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U,
            0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
            0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U,
            0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
            0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU,
            0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
            0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
            0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
            0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U,
            0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
            0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U,
            0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
            0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U,
            0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
            0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U,
            0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U
        };

        std::array<uint32_t, 64> m{};
        for (size_t i = 0U, j = 0U; i < 16U; ++i, j += 4U) {
            m[i] = (static_cast<uint32_t>(data_[j]) << 24U) |
                   (static_cast<uint32_t>(data_[j + 1U]) << 16U) |
                   (static_cast<uint32_t>(data_[j + 2U]) << 8U) |
                   static_cast<uint32_t>(data_[j + 3U]);
        }
        for (size_t i = 16U; i < 64U; ++i) {
            const uint32_t s0 = rotr(m[i - 15U], 7U) ^ rotr(m[i - 15U], 18U) ^ (m[i - 15U] >> 3U);
            const uint32_t s1 = rotr(m[i - 2U], 17U) ^ rotr(m[i - 2U], 19U) ^ (m[i - 2U] >> 10U);
            m[i] = m[i - 16U] + s0 + m[i - 7U] + s1;
        }

        uint32_t a = state_[0];
        uint32_t b = state_[1];
        uint32_t c = state_[2];
        uint32_t d = state_[3];
        uint32_t e = state_[4];
        uint32_t f = state_[5];
        uint32_t g = state_[6];
        uint32_t h = state_[7];

        for (size_t i = 0U; i < 64U; ++i) {
            const uint32_t S1 = rotr(e, 6U) ^ rotr(e, 11U) ^ rotr(e, 25U);
            const uint32_t ch = (e & f) ^ ((~e) & g);
            const uint32_t temp1 = h + S1 + ch + k[i] + m[i];
            const uint32_t S0 = rotr(a, 2U) ^ rotr(a, 13U) ^ rotr(a, 22U);
            const uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
            const uint32_t temp2 = S0 + maj;

            h = g;
            g = f;
            f = e;
            e = d + temp1;
            d = c;
            c = b;
            b = a;
            a = temp1 + temp2;
        }

        state_[0] += a;
        state_[1] += b;
        state_[2] += c;
        state_[3] += d;
        state_[4] += e;
        state_[5] += f;
        state_[6] += g;
        state_[7] += h;
    }
};

// ============================================================================
// 2. Configuration Struct & Deterministic INI Parser
// ============================================================================
struct AuditConfig {
    // Constitutive invariants
    double K_3 = 3.0;
    double T_M = 5.000000;
    double T_A = 5.4704554;
    double eta_w = 0.04;
    double tau_0_s = 877.75;
    double vc_benchmark_mps = 939.02;

    // TPC geometry & space-charge parameters
    double L_tof_m = 16.5;
    double x_0_m = 0.0;
    double y_0_m = 0.085;
    double r_0_m = 0.018;
    double v_ref_mps = 950.0;
    double eta_sc_nominal_s = 1.2e-9;
    double eta_sc_guard_s = 2.0e-5;
    double G_guard_bound = 1.6;
    double delta_perp_0_m = 2.5e-4;
    double delta_par_0_m = 1.8e-4;

    // Guardrails
    double dt_eff_min_s = 1.0e-6;
    double v_min_mps = 50.0;
    double v_max_mps = 10000.0;
    double x_min_m = -0.150;
    double x_max_m = 0.150;
    double y_min_m = 0.005;
    double y_max_m = 0.165;
    double banach_rel_tol = 1.0e-14;
    int banach_max_iter = 24;

    // Flux envelope & quadrature
    double v_peak_mps = 850.0;
    double sigma_v_mps = 450.0;
    double power_exp = 1.2;
    int simpson_panels = 200;

    // Covariance & nuisance prior sweep
    double rho_edge = 0.25;
    double sigma_beta_matched_s = 0.65;
    std::vector<double> sigma_beta_sweep_s = {0.0, 0.25, 0.65, 1.25, 2.00};
    double regime_B_lum_scale = 2.5;
    double regime_B_edge_divisor = 2.0;

    // Regime A cohorts
    std::vector<double> v_min_A = {390.0, 520.0, 715.0, 910.0, 1135.0, 1395.0};
    std::vector<double> v_max_A = {520.0, 715.0, 910.0, 1135.0, 1395.0, 1650.0};
    std::vector<double> v_cent_A = {450.0, 620.0, 810.0, 1020.0, 1260.0, 1550.0};
    std::vector<double> sigma_stat_A = {1.10, 0.90, 0.80, 0.85, 1.00, 1.25};
    std::vector<double> sigma_edge_A = {0.45, 0.35, 0.28, 0.24, 0.22, 0.20};

    // VCN cohort B0 for Regime B
    double b0_v_min = 180.0;
    double b0_v_max = 390.0;
    double b0_v_cent = 260.0;
    double b0_sigma_stat = 1.15;
    double b0_sigma_edge = 0.28;

    // Variable Projection + Brent 1D optimizer
    double vc_min_mps = 300.0;
    double vc_max_mps = 2000.0;
    int grid_points = 65;
    double brent_rel_tol = 1.0e-12;
    int brent_max_iter = 100;

    // Cryptographic SHA-256 blinding
    std::string salt_passphrase = "BL05-PRC-2026-AUDIT-SALT-V3";
    double global_half_span_s = 15.0;
    double cohort_mask_rms_s = 1.50;

    // CKM parameters
    double K_eff_cms_s = 4905.7;
    double K_eff_seng_s = 4900.6;
    double g_A_post2002 = 1.27622;
    double g_A_perkeo3 = 1.27641;
    double g_A_pdg = 1.2754;
    double V_us = 0.2243;
    double V_ub = 0.00382;

    // Monte Carlo & parity tolerance
    int default_trials = 10000;
    uint64_t rng_seed = 20261202ULL;
    double parity_rel_tol = 2.0e-13;
};

static std::string trim_str(const std::string& s) {
    const size_t first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
        return "";
    }
    const size_t last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1U);
}

static std::vector<double> parse_csv_doubles(const std::string& s) {
    std::vector<double> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, ',')) {
        const std::string t = trim_str(item);
        if (!t.empty()) {
            out.push_back(std::stod(t));
        }
    }
    return out;
}

static AuditConfig load_ini_config(const std::string& path) {
    AuditConfig cfg;
    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        throw std::runtime_error("Unable to open INI configuration file: " + path);
    }

    std::string section;
    std::string line;
    while (std::getline(ifs, line)) {
        const size_t hash_pos = line.find('#');
        if (hash_pos != std::string::npos) {
            line = line.substr(0U, hash_pos);
        }
        line = trim_str(line);
        if (line.empty()) {
            continue;
        }
        if (line.front() == '[' && line.back() == ']') {
            section = trim_str(line.substr(1U, line.size() - 2U));
            continue;
        }
        const size_t eq_pos = line.find('=');
        if (eq_pos == std::string::npos) {
            continue;
        }
        const std::string key = trim_str(line.substr(0U, eq_pos));
        const std::string val = trim_str(line.substr(eq_pos + 1U));
        const std::string sk = section + "." + key;

        if (sk == "constitutive.K_3") cfg.K_3 = std::stod(val);
        else if (sk == "constitutive.T_M") cfg.T_M = std::stod(val);
        else if (sk == "constitutive.T_A") cfg.T_A = std::stod(val);
        else if (sk == "constitutive.eta_w") cfg.eta_w = std::stod(val);
        else if (sk == "constitutive.tau_0_s") cfg.tau_0_s = std::stod(val);
        else if (sk == "constitutive.vc_benchmark_mps") cfg.vc_benchmark_mps = std::stod(val);
        else if (sk == "tpc_geometry.L_tof_m") cfg.L_tof_m = std::stod(val);
        else if (sk == "tpc_geometry.x_0_m") cfg.x_0_m = std::stod(val);
        else if (sk == "tpc_geometry.y_0_m") cfg.y_0_m = std::stod(val);
        else if (sk == "tpc_geometry.r_0_m") cfg.r_0_m = std::stod(val);
        else if (sk == "tpc_geometry.v_ref_mps") cfg.v_ref_mps = std::stod(val);
        else if (sk == "tpc_geometry.eta_sc_nominal_s") cfg.eta_sc_nominal_s = std::stod(val);
        else if (sk == "tpc_geometry.eta_sc_guard_s") cfg.eta_sc_guard_s = std::stod(val);
        else if (sk == "tpc_geometry.G_guard_bound") cfg.G_guard_bound = std::stod(val);
        else if (sk == "tpc_geometry.delta_perp_0_m") cfg.delta_perp_0_m = std::stod(val);
        else if (sk == "tpc_geometry.delta_par_0_m") cfg.delta_par_0_m = std::stod(val);
        else if (sk == "guardrails.dt_eff_min_s") cfg.dt_eff_min_s = std::stod(val);
        else if (sk == "guardrails.v_min_mps") cfg.v_min_mps = std::stod(val);
        else if (sk == "guardrails.v_max_mps") cfg.v_max_mps = std::stod(val);
        else if (sk == "guardrails.x_min_m") cfg.x_min_m = std::stod(val);
        else if (sk == "guardrails.x_max_m") cfg.x_max_m = std::stod(val);
        else if (sk == "guardrails.y_min_m") cfg.y_min_m = std::stod(val);
        else if (sk == "guardrails.y_max_m") cfg.y_max_m = std::stod(val);
        else if (sk == "guardrails.banach_rel_tol") cfg.banach_rel_tol = std::stod(val);
        else if (sk == "guardrails.banach_max_iter") cfg.banach_max_iter = std::stoi(val);
        else if (sk == "flux_quadrature.v_peak_mps") cfg.v_peak_mps = std::stod(val);
        else if (sk == "flux_quadrature.sigma_v_mps") cfg.sigma_v_mps = std::stod(val);
        else if (sk == "flux_quadrature.power_exp") cfg.power_exp = std::stod(val);
        else if (sk == "flux_quadrature.simpson_panels") cfg.simpson_panels = std::stoi(val);
        else if (sk == "covariance.rho_edge") cfg.rho_edge = std::stod(val);
        else if (sk == "covariance.sigma_beta_matched_s") cfg.sigma_beta_matched_s = std::stod(val);
        else if (sk == "covariance.sigma_beta_sweep_s") cfg.sigma_beta_sweep_s = parse_csv_doubles(val);
        else if (sk == "covariance.regime_B_lum_scale") cfg.regime_B_lum_scale = std::stod(val);
        else if (sk == "covariance.regime_B_edge_divisor") cfg.regime_B_edge_divisor = std::stod(val);
        else if (sk == "cohorts_regime_A.v_min_mps") cfg.v_min_A = parse_csv_doubles(val);
        else if (sk == "cohorts_regime_A.v_max_mps") cfg.v_max_A = parse_csv_doubles(val);
        else if (sk == "cohorts_regime_A.v_cent_mps") cfg.v_cent_A = parse_csv_doubles(val);
        else if (sk == "cohorts_regime_A.sigma_stat_s") cfg.sigma_stat_A = parse_csv_doubles(val);
        else if (sk == "cohorts_regime_A.sigma_edge_s") cfg.sigma_edge_A = parse_csv_doubles(val);
        else if (sk == "cohort_B0_vcn.v_min_mps") cfg.b0_v_min = std::stod(val);
        else if (sk == "cohort_B0_vcn.v_max_mps") cfg.b0_v_max = std::stod(val);
        else if (sk == "cohort_B0_vcn.v_cent_mps") cfg.b0_v_cent = std::stod(val);
        else if (sk == "cohort_B0_vcn.sigma_stat_s") cfg.b0_sigma_stat = std::stod(val);
        else if (sk == "cohort_B0_vcn.sigma_edge_s") cfg.b0_sigma_edge = std::stod(val);
        else if (sk == "varpro_optimizer.vc_min_mps") cfg.vc_min_mps = std::stod(val);
        else if (sk == "varpro_optimizer.vc_max_mps") cfg.vc_max_mps = std::stod(val);
        else if (sk == "varpro_optimizer.grid_points") cfg.grid_points = std::stoi(val);
        else if (sk == "varpro_optimizer.brent_rel_tol") cfg.brent_rel_tol = std::stod(val);
        else if (sk == "varpro_optimizer.brent_max_iter") cfg.brent_max_iter = std::stoi(val);
        else if (sk == "blinding.salt_passphrase") cfg.salt_passphrase = val;
        else if (sk == "blinding.global_half_span_s") cfg.global_half_span_s = std::stod(val);
        else if (sk == "blinding.cohort_mask_rms_s") cfg.cohort_mask_rms_s = std::stod(val);
        else if (sk == "ckm_electroweak.K_eff_cms_s") cfg.K_eff_cms_s = std::stod(val);
        else if (sk == "ckm_electroweak.K_eff_seng_s") cfg.K_eff_seng_s = std::stod(val);
        else if (sk == "ckm_electroweak.g_A_post2002") cfg.g_A_post2002 = std::stod(val);
        else if (sk == "ckm_electroweak.g_A_perkeo3") cfg.g_A_perkeo3 = std::stod(val);
        else if (sk == "ckm_electroweak.g_A_pdg") cfg.g_A_pdg = std::stod(val);
        else if (sk == "ckm_electroweak.V_us") cfg.V_us = std::stod(val);
        else if (sk == "ckm_electroweak.V_ub") cfg.V_ub = std::stod(val);
        else if (sk == "monte_carlo.default_trials") cfg.default_trials = std::stoi(val);
        else if (sk == "monte_carlo.rng_seed") cfg.rng_seed = std::stoull(val);
        else if (sk == "monte_carlo.parity_rel_tol") cfg.parity_rel_tol = std::stod(val);
    }
    return cfg;
}

// ============================================================================
// 3. Space-Charge Electrostatics, Vertex Restoration & Banach ToF Solver
// ============================================================================
static inline double clip_val(double x, double lo, double hi) {
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

static inline double geom_kernel_g(double y, double y0, double r0) {
    const double num = y0 * y0 + r0 * r0;
    const double dy = y - y0;
    const double den = dy * dy + r0 * r0;
    return 0.5 * std::log(num / den);
}

struct VertexRestoreResult {
    double x_true;
    double y_true;
    bool boundary_clipped;
};

static VertexRestoreResult restore_vertex(
    double x_rec, double y_rec, double v, const AuditConfig& cfg
) {
    const double dx = x_rec - cfg.x_0_m;
    const double dy = y_rec - cfg.y_0_m;
    const double r_sc = std::sqrt(dx * dx + dy * dy + cfg.r_0_m * cfg.r_0_m);
    const double scale = cfg.v_ref_mps / v;
    const double x_raw = x_rec - (cfg.delta_perp_0_m * scale) * (dx / r_sc);
    const double y_raw = y_rec - (cfg.delta_par_0_m * scale) * (dy / r_sc);
    const double x_cl = clip_val(x_raw, cfg.x_min_m, cfg.x_max_m);
    const double y_cl = clip_val(y_raw, cfg.y_min_m, cfg.y_max_m);
    const bool clipped = (x_cl != x_raw) || (y_cl != y_raw);
    return {x_cl, y_cl, clipped};
}

struct BanachToFResult {
    double v_mps;
    int iterations;
    bool rejected_floor;
};

static BanachToFResult solve_banach_tof(
    double dt_raw, double y_true, double eta_sc, const AuditConfig& cfg
) {
    if (dt_raw <= cfg.dt_eff_min_s) {
        return {0.0, 0, true};
    }
    double v_curr = clip_val(cfg.L_tof_m / dt_raw, cfg.v_min_mps, cfg.v_max_mps);
    const double g_val = geom_kernel_g(y_true, cfg.y_0_m, cfg.r_0_m);
    for (int m = 1; m <= cfg.banach_max_iter; ++m) {
        const double dt_drift = eta_sc * (cfg.v_ref_mps / v_curr) * g_val;
        const double dt_eff = dt_raw - dt_drift;
        if (dt_eff <= cfg.dt_eff_min_s) {
            return {0.0, m, true};
        }
        const double v_next = clip_val(cfg.L_tof_m / dt_eff, cfg.v_min_mps, cfg.v_max_mps);
        if (std::abs(v_next - v_curr) <= cfg.banach_rel_tol * v_next) {
            return {v_next, m, false};
        }
        v_curr = v_next;
    }
    return {v_curr, cfg.banach_max_iter, false};
}

// ============================================================================
// 4. Five-Mode & Fibonacci-Prime Activation + 200-Panel Simpson Quadrature
// ============================================================================
enum class ScheduleType {
    Canonical5Mode,
    FibPrimeS0
};

static inline double flux_envelope(double v, const AuditConfig& cfg) {
    const double z = (v - cfg.v_peak_mps) / cfg.sigma_v_mps;
    return std::exp(-0.5 * z * z) * std::pow(v / cfg.v_peak_mps, cfg.power_exp);
}

static inline double psi_activation(
    double v, double vc, ScheduleType sched, const AuditConfig& cfg
) {
    const double phi_3d = cfg.T_M / cfg.K_3;
    double sum_s = 0.0;
    if (sched == ScheduleType::Canonical5Mode) {
        for (int k = 1; k <= 5; ++k) {
            const double vk = vc * std::pow(static_cast<double>(k) / cfg.K_3, phi_3d);
            sum_s += 0.5 * (1.0 + std::tanh((v - vk) / (cfg.eta_w * vk)));
        }
        return sum_s;
    } else {
        static constexpr std::array<int, 5> fp_nodes = {1, 2, 3, 5, 13};
        for (int n : fp_nodes) {
            const double vn = vc * std::pow(static_cast<double>(n) / cfg.K_3, phi_3d);
            sum_s += 0.5 * (1.0 + std::tanh((v - vn) / (cfg.eta_w * vn)));
        }
        // Uniform s = 0 denominator over n in {1, 2, 3, 5} is 4.0 -> weight T_M / 4.0
        return (cfg.T_M / 4.0) * sum_s;
    }
}

static std::vector<double> compute_dwell_gains(
    const std::vector<double>& v_min_vec,
    const std::vector<double>& v_max_vec,
    double vc,
    double R_T,
    ScheduleType sched,
    const AuditConfig& cfg
) {
    int n_pan = cfg.simpson_panels;
    if (n_pan < 2) n_pan = 2;
    if ((n_pan % 2) != 0) ++n_pan;

    const size_t n_bins = v_min_vec.size();
    std::vector<double> gains(n_bins, 1.0);

    for (size_t i = 0U; i < n_bins; ++i) {
        const double vmin = v_min_vec[i];
        const double vmax = v_max_vec[i];
        const double h = (vmax - vmin) / static_cast<double>(n_pan);

        double i_num = 0.0;
        double i_den = 0.0;
        for (int j = 0; j <= n_pan; ++j) {
            const double vj = vmin + static_cast<double>(j) * h;
            double cj = 1.0;
            if (j > 0 && j < n_pan) {
                cj = ((j % 2) == 1) ? 4.0 : 2.0;
            }
            const double w_dwell = cj * (flux_envelope(vj, cfg) / vj);
            const double psi_val = psi_activation(vj, vc, sched, cfg);
            i_num += w_dwell * (1.0 - R_T * psi_val);
            i_den += w_dwell;
        }
        const double num_int = (h / 3.0) * i_num;
        const double den_int = (h / 3.0) * i_den;
        gains[i] = 1.0 / (num_int / den_int);
    }
    return gains;
}

// ============================================================================
// 5. Pure-Loop Cholesky Decomposition, Forward Substitution & VarPro + Brent
// ============================================================================
using Matrix = std::vector<std::vector<double>>;

static Matrix build_covariance(
    const std::vector<double>& sig_stat,
    const std::vector<double>& sig_edge,
    double rho_edge
) {
    const size_t n = sig_stat.size();
    Matrix cov(n, std::vector<double>(n, 0.0));
    for (size_t i = 0U; i < n; ++i) {
        for (size_t j = 0U; j < n; ++j) {
            const double corr = (i == j) ? 1.0 : rho_edge;
            cov[i][j] = corr * sig_edge[i] * sig_edge[j];
            if (i == j) {
                cov[i][j] += sig_stat[i] * sig_stat[i];
            }
        }
    }
    return cov;
}

static Matrix cholesky_lower(const Matrix& A) {
    const size_t n = A.size();
    Matrix L(n, std::vector<double>(n, 0.0));
    for (size_t i = 0U; i < n; ++i) {
        for (size_t j = 0U; j <= i; ++j) {
            double sum = A[i][j];
            for (size_t k = 0U; k < j; ++k) {
                sum -= L[i][k] * L[j][k];
            }
            if (i == j) {
                if (sum <= 0.0) {
                    throw std::runtime_error("Covariance matrix is not positive definite");
                }
                L[i][i] = std::sqrt(sum);
            } else {
                L[i][j] = sum / L[j][j];
            }
        }
    }
    return L;
}

static std::vector<double> forward_substitute(
    const Matrix& L, const std::vector<double>& b
) {
    const size_t n = L.size();
    std::vector<double> x(n, 0.0);
    for (size_t i = 0U; i < n; ++i) {
        double sum = b[i];
        for (size_t k = 0U; k < i; ++k) {
            sum -= L[i][k] * x[k];
        }
        x[i] = sum / L[i][i];
    }
    return x;
}

static double dot_vec(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (size_t i = 0U; i < a.size(); ++i) {
        s += a[i] * b[i];
    }
    return s;
}

static double cholesky_det_from_L(const Matrix& L) {
    double det_l = 1.0;
    for (size_t i = 0U; i < L.size(); ++i) {
        det_l *= L[i][i];
    }
    return det_l * det_l;
}

static double cholesky_frobenius_residual(const Matrix& L, const Matrix& A) {
    const size_t n = A.size();
    double sum_sq = 0.0;
    for (size_t i = 0U; i < n; ++i) {
        for (size_t j = 0U; j < n; ++j) {
            double prod = 0.0;
            const size_t k_max = (i < j) ? i : j;
            for (size_t k = 0U; k <= k_max; ++k) {
                prod += L[i][k] * L[j][k];
            }
            const double diff = prod - A[i][j];
            sum_sq += diff * diff;
        }
    }
    return std::sqrt(sum_sq);
}

static double weighted_collinearity_r2(
    const Matrix& L,
    const std::vector<double>& y_vec,
    const std::vector<double>& u_vec
) {
    const std::vector<double> ones(y_vec.size(), 1.0);
    const auto yw = forward_substitute(L, y_vec);
    const auto uw = forward_substitute(L, u_vec);
    const auto ow = forward_substitute(L, ones);

    const double oo = dot_vec(ow, ow);
    const double oy = dot_vec(ow, yw);
    const double ou = dot_vec(ow, uw);

    std::vector<double> y_perp(yw.size(), 0.0);
    std::vector<double> u_perp(uw.size(), 0.0);
    for (size_t i = 0U; i < yw.size(); ++i) {
        y_perp[i] = yw[i] - (oy / oo) * ow[i];
        u_perp[i] = uw[i] - (ou / oo) * ow[i];
    }
    const double yu = dot_vec(y_perp, u_perp);
    const double yy = dot_vec(y_perp, y_perp);
    const double uu = dot_vec(u_perp, u_perp);
    return (yu * yu) / (yy * uu);
}

struct InnerGLSResult {
    double chi2_aug;
    double tau0_hat;
    double beta_hat;
};

static InnerGLSResult solve_inner_gls(
    const std::vector<double>& yw,
    const std::vector<double>& gw,
    const std::vector<double>& uw,
    double sigma_beta
) {
    const double gg = dot_vec(gw, gw);
    const double gy = dot_vec(gw, yw);
    if (sigma_beta <= 0.0) {
        const double tau_hat = gy / gg;
        double rss = 0.0;
        for (size_t i = 0U; i < yw.size(); ++i) {
            const double r = yw[i] - tau_hat * gw[i];
            rss += r * r;
        }
        return {rss, tau_hat, 0.0};
    }

    const double gu = dot_vec(gw, uw);
    const double uu_pen = dot_vec(uw, uw) + 1.0 / (sigma_beta * sigma_beta);
    const double uy = dot_vec(uw, yw);
    const double det = gg * uu_pen - gu * gu;

    const double tau_hat = (uu_pen * gy - gu * uy) / det;
    const double beta_hat = (-gu * gy + gg * uy) / det;

    double rss = 0.0;
    for (size_t i = 0U; i < yw.size(); ++i) {
        const double r = yw[i] - tau_hat * gw[i] - beta_hat * uw[i];
        rss += r * r;
    }
    const double pen = (beta_hat / sigma_beta) * (beta_hat / sigma_beta);
    return {rss + pen, tau_hat, beta_hat};
}

struct VarProFitResult {
    double chi2_min;
    double tau0_hat;
    double beta_hat;
    double vc_hat;
};

static VarProFitResult fit_varpro_h1(
    const Matrix& L,
    const std::vector<double>& y_obs,
    const std::vector<double>& u_1v,
    const std::vector<double>& v_min_vec,
    const std::vector<double>& v_max_vec,
    double R_T,
    double sigma_beta,
    ScheduleType sched,
    const AuditConfig& cfg
) {
    const auto yw = forward_substitute(L, y_obs);
    const auto uw = forward_substitute(L, u_1v);

    auto eval_profile = [&](double vc_trial) -> InnerGLSResult {
        const auto g_vec = compute_dwell_gains(v_min_vec, v_max_vec, vc_trial, R_T, sched, cfg);
        const auto gw = forward_substitute(L, g_vec);
        return solve_inner_gls(yw, gw, uw, sigma_beta);
    };

    const int n_grid = (cfg.grid_points < 3) ? 3 : cfg.grid_points;
    const double step = (cfg.vc_max_mps - cfg.vc_min_mps) / static_cast<double>(n_grid - 1);

    std::vector<double> vc_grid(static_cast<size_t>(n_grid), 0.0);
    std::vector<InnerGLSResult> grid_res(static_cast<size_t>(n_grid));

    size_t best_idx = 0U;
    for (int g = 0; g < n_grid; ++g) {
        const size_t idx = static_cast<size_t>(g);
        vc_grid[idx] = cfg.vc_min_mps + static_cast<double>(g) * step;
        grid_res[idx] = eval_profile(vc_grid[idx]);
        if (grid_res[idx].chi2_aug < grid_res[best_idx].chi2_aug) {
            best_idx = idx;
        }
    }

    double a = cfg.vc_min_mps;
    double b = cfg.vc_max_mps;
    double x = vc_grid[best_idx];
    InnerGLSResult fx_res = grid_res[best_idx];

    const size_t last_idx = static_cast<size_t>(n_grid - 1);
    if (best_idx == 0U) {
        a = vc_grid[0U];
        b = vc_grid[1U];
        x = 0.5 * (a + b);
        fx_res = eval_profile(x);
    } else if (best_idx == last_idx) {
        a = vc_grid[last_idx - 1U];
        b = vc_grid[last_idx];
        x = 0.5 * (a + b);
        fx_res = eval_profile(x);
    } else {
        a = vc_grid[best_idx - 1U];
        b = vc_grid[best_idx + 1U];
    }

    // Safeguarded 3-point parabolic / golden-section refinement (Brent 1973)
    static constexpr double CGOLD = 0.38196601125010515;
    static constexpr double ZEPS = 1.0e-15;

    double w = x;
    double v = x;
    double fx = fx_res.chi2_aug;
    double fw = fx;
    double fv = fx;
    double d = 0.0;
    double e = 0.0;

    for (int iter = 0; iter < cfg.brent_max_iter; ++iter) {
        const double xm = 0.5 * (a + b);
        const double tol1 = cfg.brent_rel_tol * std::abs(x) + ZEPS;
        const double tol2 = 2.0 * tol1;

        if (std::abs(x - xm) <= (tol2 - 0.5 * (b - a))) {
            break;
        }

        if (std::abs(e) > tol1) {
            const double r = (x - w) * (fx - fv);
            double q = (x - v) * (fx - fw);
            double p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) {
                p = -p;
            }
            q = std::abs(q);
            const double etemp = e;
            e = d;
            if (std::abs(p) >= std::abs(0.5 * q * etemp) ||
                p <= q * (a - x) ||
                p >= q * (b - x)) {
                e = (x >= xm) ? (a - x) : (b - x);
                d = CGOLD * e;
            } else {
                d = p / q;
                const double u_try = x + d;
                if ((u_try - a) < tol2 || (b - u_try) < tol2) {
                    d = (xm >= x) ? tol1 : -tol1;
                }
            }
        } else {
            e = (x >= xm) ? (a - x) : (b - x);
            d = CGOLD * e;
        }

        const double u = (std::abs(d) >= tol1) ? (x + d) : (x + ((d > 0.0) ? tol1 : -tol1));
        const InnerGLSResult fu_res = eval_profile(u);
        const double fu = fu_res.chi2_aug;

        if (fu <= fx) {
            if (u >= x) {
                a = x;
            } else {
                b = x;
            }
            v = w;
            fv = fw;
            w = x;
            fw = fx;
            x = u;
            fx = fu;
            fx_res = fu_res;
        } else {
            if (u < x) {
                a = u;
            } else {
                b = u;
            }
            if (fu <= fw || w == x) {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if (fu <= fv || v == x || v == w) {
                v = u;
                fv = fu;
            }
        }
    }

    if (grid_res[best_idx].chi2_aug < fx_res.chi2_aug) {
        return {
            grid_res[best_idx].chi2_aug,
            grid_res[best_idx].tau0_hat,
            grid_res[best_idx].beta_hat,
            vc_grid[best_idx]
        };
    }
    return {fx_res.chi2_aug, fx_res.tau0_hat, fx_res.beta_hat, x};
}

// ============================================================================
// 6. Two-Tier Cryptographic SHA-256 Cohort Blinding (Appendix C)
// ============================================================================
struct BlindingOutput {
    double delta_glob_s;
    std::vector<double> delta_sha_s;
    std::vector<double> tau_blind_s;
};

static BlindingOutput compute_sha256_blinding(
    const std::vector<double>& tau_asimov, const AuditConfig& cfg
) {
    static constexpr double TWO_POW_64 = 18446744073709551616.0;
    const uint64_t u0 = SHA256::leading_u64_be(cfg.salt_passphrase + ":GLOBAL");
    const double u0_unit = static_cast<double>(u0) / static_cast<double>(UINT64_MAX);
    const double delta_glob = -cfg.global_half_span_s + 2.0 * cfg.global_half_span_s * u0_unit;

    const size_t n_c = tau_asimov.size();
    std::vector<double> z_raw(n_c, 0.0);
    double z_mean = 0.0;

    for (size_t k = 0U; k < n_c; ++k) {
        const size_t cohort_idx = k + 1U;
        const std::string prefix = cfg.salt_passphrase + ":COHORT:" + std::to_string(cohort_idx);
        const uint64_t ua = SHA256::leading_u64_be(prefix + ":A");
        const uint64_t ub = SHA256::leading_u64_be(prefix + ":B");

        const double u1 = (static_cast<double>(ua) + 0.5) / TWO_POW_64;
        const double u2 = (static_cast<double>(ub) + 0.5) / TWO_POW_64;
        const double rad = std::sqrt(-2.0 * std::log(u1));
        z_raw[k] = rad * std::cos(2.0 * PI_VAL * u2);
        z_mean += z_raw[k];
    }
    z_mean /= static_cast<double>(n_c);

    double sum_sq = 0.0;
    for (size_t k = 0U; k < n_c; ++k) {
        z_raw[k] -= z_mean;
        sum_sq += z_raw[k] * z_raw[k];
    }
    const double pop_rms = std::sqrt(sum_sq / static_cast<double>(n_c));

    std::vector<double> mask(n_c, 0.0);
    std::vector<double> blinded(n_c, 0.0);
    for (size_t k = 0U; k < n_c; ++k) {
        mask[k] = cfg.cohort_mask_rms_s * (z_raw[k] / pop_rms);
        blinded[k] = tau_asimov[k] + delta_glob + mask[k];
    }
    return {delta_glob, mask, blinded};
}

// ============================================================================
// 7. Complete 27-Entry Deterministic Audit Bundle & Golden JSON Fixture
// ============================================================================
struct GoldenFixture27 {
    // 1-3: constitutive_invariants
    double gamma_T;
    double R_T;
    double tau_inf_s;
    // 4-6: banach_tof_inverter
    double G_max;
    double nominal_g_prime_max;
    double guard_kappa_max;
    // 7-8: vertex_centerline_null
    double vertex_centerline_dx_m;
    double vertex_centerline_dy_m;
    // 9: cohort_dwell_gains_A
    std::vector<double> cohort_dwell_gains_A;
    // 10: cohort_asimov_tau_A
    std::vector<double> cohort_asimov_tau_A;
    // 11-13: sha256_blinding_v3
    double sha256_delta_glob_s;
    std::vector<double> sha256_cohort_mask_A_s;
    std::vector<double> sha256_blinded_tau_A_s;
    // 14-15: cholesky_factor_check
    double cholesky_det_sigma_A;
    double cholesky_frobenius_err_A;
    // 16-17: collinearity_r2
    double collinearity_r2_regime_A;
    double collinearity_r2_regime_B;
    // 18-19: null_fit_matched_A
    double null_fit_matched_A_tau0_s;
    double null_fit_matched_A_beta_sc_s;
    // 20-22: varpro_h1_recovery_A
    double varpro_h1_A_tau0_s;
    double varpro_h1_A_vc_mps;
    double varpro_h1_A_chi2;
    // 23-24: asimov_sweep_table2
    std::vector<double> asimov_dchi2_sweep_A;
    std::vector<double> asimov_dchi2_sweep_B;
    // 25: fibprime_s0_discrim_A
    std::vector<double> fibprime_s0_A_dchi2_and_vc;
    // 26-27: ckm_unitarity_shift
    double ckm_V_ud_rest;
    double ckm_unitarity_residual_rest;
};

static GoldenFixture27 evaluate_golden_27(const AuditConfig& cfg) {
    GoldenFixture27 out{};

    // IDs 1-3
    out.gamma_T = (cfg.T_A - cfg.T_M) / (cfg.T_A + cfg.T_M);
    out.R_T = out.gamma_T * out.gamma_T;
    out.tau_inf_s = cfg.tau_0_s / (1.0 - cfg.T_M * out.R_T);

    // IDs 4-6
    out.G_max = geom_kernel_g(cfg.y_0_m, cfg.y_0_m, cfg.r_0_m);
    out.nominal_g_prime_max = (cfg.eta_sc_nominal_s * cfg.v_ref_mps * out.G_max) / cfg.L_tof_m;
    out.guard_kappa_max = (cfg.eta_sc_guard_s * cfg.v_ref_mps * cfg.G_guard_bound) / cfg.L_tof_m;

    // IDs 7-8
    const auto vtx0 = restore_vertex(cfg.x_0_m, cfg.y_0_m, cfg.v_ref_mps, cfg);
    out.vertex_centerline_dx_m = vtx0.x_true - cfg.x_0_m;
    out.vertex_centerline_dy_m = vtx0.y_true - cfg.y_0_m;

    // IDs 9-10 (Regime A)
    out.cohort_dwell_gains_A = compute_dwell_gains(
        cfg.v_min_A, cfg.v_max_A, cfg.vc_benchmark_mps, out.R_T,
        ScheduleType::Canonical5Mode, cfg
    );
    out.cohort_asimov_tau_A.resize(out.cohort_dwell_gains_A.size(), 0.0);
    for (size_t i = 0U; i < out.cohort_dwell_gains_A.size(); ++i) {
        out.cohort_asimov_tau_A[i] = cfg.tau_0_s * out.cohort_dwell_gains_A[i];
    }

    // IDs 11-13
    const auto blind = compute_sha256_blinding(out.cohort_asimov_tau_A, cfg);
    out.sha256_delta_glob_s = blind.delta_glob_s;
    out.sha256_cohort_mask_A_s = blind.delta_sha_s;
    out.sha256_blinded_tau_A_s = blind.tau_blind_s;

    // Regime B cohort construction
    std::vector<double> v_min_B = {cfg.b0_v_min};
    std::vector<double> v_max_B = {cfg.b0_v_max};
    std::vector<double> v_cent_B = {cfg.b0_v_cent};
    std::vector<double> sig_stat_B = {cfg.b0_sigma_stat};
    std::vector<double> sig_edge_B = {cfg.b0_sigma_edge};

    const double stat_div = std::sqrt(cfg.regime_B_lum_scale);
    for (size_t i = 0U; i < cfg.v_min_A.size(); ++i) {
        v_min_B.push_back(cfg.v_min_A[i]);
        v_max_B.push_back(cfg.v_max_A[i]);
        v_cent_B.push_back(cfg.v_cent_A[i]);
        sig_stat_B.push_back(cfg.sigma_stat_A[i] / stat_div);
        sig_edge_B.push_back(cfg.sigma_edge_A[i] / cfg.regime_B_edge_divisor);
    }

    const auto gains_B = compute_dwell_gains(
        v_min_B, v_max_B, cfg.vc_benchmark_mps, out.R_T,
        ScheduleType::Canonical5Mode, cfg
    );
    std::vector<double> tau_asimov_B(gains_B.size(), 0.0);
    for (size_t i = 0U; i < gains_B.size(); ++i) {
        tau_asimov_B[i] = cfg.tau_0_s * gains_B[i];
    }

    // IDs 14-15: Covariance & Cholesky
    const Matrix Sigma_A = build_covariance(cfg.sigma_stat_A, cfg.sigma_edge_A, cfg.rho_edge);
    const Matrix L_A = cholesky_lower(Sigma_A);
    out.cholesky_det_sigma_A = cholesky_det_from_L(L_A);
    out.cholesky_frobenius_err_A = cholesky_frobenius_residual(L_A, Sigma_A);

    const Matrix Sigma_B = build_covariance(sig_stat_B, sig_edge_B, cfg.rho_edge);
    const Matrix L_B = cholesky_lower(Sigma_B);

    // 1/v basis vectors
    std::vector<double> u_A(cfg.v_cent_A.size(), 0.0);
    for (size_t i = 0U; i < cfg.v_cent_A.size(); ++i) {
        u_A[i] = (cfg.v_ref_mps / cfg.v_cent_A[i]) - 1.0;
    }
    std::vector<double> u_B(v_cent_B.size(), 0.0);
    for (size_t i = 0U; i < v_cent_B.size(); ++i) {
        u_B[i] = (cfg.v_ref_mps / v_cent_B[i]) - 1.0;
    }

    // IDs 16-17: Collinearity R^2
    out.collinearity_r2_regime_A = weighted_collinearity_r2(L_A, out.cohort_asimov_tau_A, u_A);
    out.collinearity_r2_regime_B = weighted_collinearity_r2(L_B, tau_asimov_B, u_B);

    // IDs 18-19: Matched H0 fit on Regime A
    const std::vector<double> ones_A(cfg.v_cent_A.size(), 1.0);
    const auto yw_A = forward_substitute(L_A, out.cohort_asimov_tau_A);
    const auto ow_A = forward_substitute(L_A, ones_A);
    const auto uw_A = forward_substitute(L_A, u_A);
    const auto h0_matched_A = solve_inner_gls(yw_A, ow_A, uw_A, cfg.sigma_beta_matched_s);
    out.null_fit_matched_A_tau0_s = h0_matched_A.tau0_hat;
    out.null_fit_matched_A_beta_sc_s = h0_matched_A.beta_hat;

    // IDs 20-22: VarPro H1 recovery on Asimov Regime A
    const auto h1_fit_A = fit_varpro_h1(
        L_A, out.cohort_asimov_tau_A, u_A, cfg.v_min_A, cfg.v_max_A,
        out.R_T, cfg.sigma_beta_matched_s, ScheduleType::Canonical5Mode, cfg
    );
    out.varpro_h1_A_tau0_s = h1_fit_A.tau0_hat;
    out.varpro_h1_A_vc_mps = h1_fit_A.vc_hat;
    out.varpro_h1_A_chi2 = h1_fit_A.chi2_min;

    // IDs 23-24: Table 2 Asimov sweep across sigma_beta
    const std::vector<double> ones_B(v_cent_B.size(), 1.0);
    const auto yw_B = forward_substitute(L_B, tau_asimov_B);
    const auto ow_B = forward_substitute(L_B, ones_B);
    const auto uw_B = forward_substitute(L_B, u_B);

    for (double sb : cfg.sigma_beta_sweep_s) {
        const auto h0_a = solve_inner_gls(yw_A, ow_A, uw_A, sb);
        const auto h1_a = fit_varpro_h1(
            L_A, out.cohort_asimov_tau_A, u_A, cfg.v_min_A, cfg.v_max_A,
            out.R_T, sb, ScheduleType::Canonical5Mode, cfg
        );
        out.asimov_dchi2_sweep_A.push_back(h0_a.chi2_aug - h1_a.chi2_min);

        const auto h0_b = solve_inner_gls(yw_B, ow_B, uw_B, sb);
        const auto h1_b = fit_varpro_h1(
            L_B, tau_asimov_B, u_B, v_min_B, v_max_B,
            out.R_T, sb, ScheduleType::Canonical5Mode, cfg
        );
        out.asimov_dchi2_sweep_B.push_back(h0_b.chi2_aug - h1_b.chi2_min);
    }

    // ID 25: Fibonacci-prime (s = 0) discrimination on Regime A
    const auto fp_fit_A = fit_varpro_h1(
        L_A, out.cohort_asimov_tau_A, u_A, cfg.v_min_A, cfg.v_max_A,
        out.R_T, cfg.sigma_beta_matched_s, ScheduleType::FibPrimeS0, cfg
    );
    out.fibprime_s0_A_dchi2_and_vc = {
        h0_matched_A.chi2_aug - fp_fit_A.chi2_min,
        fp_fit_A.vc_hat
    };

    // IDs 26-27: CKM unitarity restoration at tau_0 = 877.75 s
    const double vud2 = cfg.K_eff_cms_s /
        (cfg.tau_0_s * (1.0 + 3.0 * cfg.g_A_post2002 * cfg.g_A_post2002));
    out.ckm_V_ud_rest = std::sqrt(vud2);
    out.ckm_unitarity_residual_rest =
        vud2 + cfg.V_us * cfg.V_us + cfg.V_ub * cfg.V_ub - 1.0;

    return out;
}

// ============================================================================
// 8. Minimal Strict IEEE-754 JSON Writer & Parser for Golden Parity Checking
// ============================================================================
static std::string fmt_d(double x) {
    std::ostringstream oss;
    oss << std::setprecision(17) << x;
    return oss.str();
}

static std::string fmt_vec(const std::vector<double>& v) {
    std::ostringstream oss;
    oss << "[";
    for (size_t i = 0U; i < v.size(); ++i) {
        if (i > 0U) oss << ", ";
        oss << fmt_d(v[i]);
    }
    oss << "]";
    return oss.str();
}

static void write_golden_json(const std::string& path, const GoldenFixture27& g) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) {
        throw std::runtime_error("Cannot open output JSON path: " + path);
    }
    ofs << "{\n"
        << "  \"schema_version\": \"3.0.0\",\n"
        << "  \"entry_count\": 27,\n"
        << "  \"entries\": {\n"
        << "    \"01_gamma_T\": " << fmt_d(g.gamma_T) << ",\n"
        << "    \"02_R_T\": " << fmt_d(g.R_T) << ",\n"
        << "    \"03_tau_inf_s\": " << fmt_d(g.tau_inf_s) << ",\n"
        << "    \"04_G_max\": " << fmt_d(g.G_max) << ",\n"
        << "    \"05_nominal_g_prime_max\": " << fmt_d(g.nominal_g_prime_max) << ",\n"
        << "    \"06_guard_kappa_max\": " << fmt_d(g.guard_kappa_max) << ",\n"
        << "    \"07_vertex_centerline_dx_m\": " << fmt_d(g.vertex_centerline_dx_m) << ",\n"
        << "    \"08_vertex_centerline_dy_m\": " << fmt_d(g.vertex_centerline_dy_m) << ",\n"
        << "    \"09_cohort_dwell_gains_A\": " << fmt_vec(g.cohort_dwell_gains_A) << ",\n"
        << "    \"10_cohort_asimov_tau_A\": " << fmt_vec(g.cohort_asimov_tau_A) << ",\n"
        << "    \"11_sha256_delta_glob_s\": " << fmt_d(g.sha256_delta_glob_s) << ",\n"
        << "    \"12_sha256_cohort_mask_A_s\": " << fmt_vec(g.sha256_cohort_mask_A_s) << ",\n"
        << "    \"13_sha256_blinded_tau_A_s\": " << fmt_vec(g.sha256_blinded_tau_A_s) << ",\n"
        << "    \"14_cholesky_det_sigma_A\": " << fmt_d(g.cholesky_det_sigma_A) << ",\n"
        << "    \"15_cholesky_frobenius_err_A\": " << fmt_d(g.cholesky_frobenius_err_A) << ",\n"
        << "    \"16_collinearity_r2_regime_A\": " << fmt_d(g.collinearity_r2_regime_A) << ",\n"
        << "    \"17_collinearity_r2_regime_B\": " << fmt_d(g.collinearity_r2_regime_B) << ",\n"
        << "    \"18_null_fit_matched_A_tau0_s\": " << fmt_d(g.null_fit_matched_A_tau0_s) << ",\n"
        << "    \"19_null_fit_matched_A_beta_sc_s\": " << fmt_d(g.null_fit_matched_A_beta_sc_s) << ",\n"
        << "    \"20_varpro_h1_A_tau0_s\": " << fmt_d(g.varpro_h1_A_tau0_s) << ",\n"
        << "    \"21_varpro_h1_A_vc_mps\": " << fmt_d(g.varpro_h1_A_vc_mps) << ",\n"
        << "    \"22_varpro_h1_A_chi2\": " << fmt_d(g.varpro_h1_A_chi2) << ",\n"
        << "    \"23_asimov_dchi2_sweep_A\": " << fmt_vec(g.asimov_dchi2_sweep_A) << ",\n"
        << "    \"24_asimov_dchi2_sweep_B\": " << fmt_vec(g.asimov_dchi2_sweep_B) << ",\n"
        << "    \"25_fibprime_s0_A_dchi2_and_vc\": " << fmt_vec(g.fibprime_s0_A_dchi2_and_vc) << ",\n"
        << "    \"26_ckm_V_ud_rest\": " << fmt_d(g.ckm_V_ud_rest) << ",\n"
        << "    \"27_ckm_unitarity_residual_rest\": " << fmt_d(g.ckm_unitarity_residual_rest) << "\n"
        << "  }\n"
        << "}\n";
}

static std::map<std::string, std::vector<double>> load_golden_entries(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs.is_open()) {
        throw std::runtime_error("Cannot open golden JSON fixture: " + path);
    }
    std::map<std::string, std::vector<double>> entries;
    bool in_entries = false;
    std::string line;
    while (std::getline(ifs, line)) {
        const std::string t = trim_str(line);
        if (t.find("\"entries\"") != std::string::npos) {
            in_entries = true;
            continue;
        }
        if (!in_entries) continue;
        if (t == "}" || t == "},") break;

        const size_t q1 = t.find('"');
        if (q1 == std::string::npos) continue;
        const size_t q2 = t.find('"', q1 + 1U);
        if (q2 == std::string::npos) continue;
        const std::string key = t.substr(q1 + 1U, q2 - q1 - 1U);

        const size_t colon = t.find(':', q2 + 1U);
        if (colon == std::string::npos) continue;
        std::string rhs = trim_str(t.substr(colon + 1U));
        if (!rhs.empty() && rhs.back() == ',') {
            rhs.pop_back();
            rhs = trim_str(rhs);
        }
        if (!rhs.empty() && rhs.front() == '[' && rhs.back() == ']') {
            entries[key] = parse_csv_doubles(rhs.substr(1U, rhs.size() - 2U));
        } else if (!rhs.empty()) {
            entries[key] = {std::stod(rhs)};
        }
    }
    return entries;
}

static double pair_rel_err(double computed, double ref) {
    if (computed == ref) {
        return 0.0;
    }
    const double diff = std::abs(computed - ref);
    const double scale = (std::abs(ref) < 1.0e-12) ? 1.0 : std::abs(ref);
    return diff / scale;
}

static bool verify_against_golden(
    const GoldenFixture27& g, const std::string& json_path, double tol
) {
    const auto ref_map = load_golden_entries(json_path);
    const std::vector<std::pair<std::string, std::vector<double>>> calc = {
        {"01_gamma_T", {g.gamma_T}},
        {"02_R_T", {g.R_T}},
        {"03_tau_inf_s", {g.tau_inf_s}},
        {"04_G_max", {g.G_max}},
        {"05_nominal_g_prime_max", {g.nominal_g_prime_max}},
        {"06_guard_kappa_max", {g.guard_kappa_max}},
        {"07_vertex_centerline_dx_m", {g.vertex_centerline_dx_m}},
        {"08_vertex_centerline_dy_m", {g.vertex_centerline_dy_m}},
        {"09_cohort_dwell_gains_A", g.cohort_dwell_gains_A},
        {"10_cohort_asimov_tau_A", g.cohort_asimov_tau_A},
        {"11_sha256_delta_glob_s", {g.sha256_delta_glob_s}},
        {"12_sha256_cohort_mask_A_s", g.sha256_cohort_mask_A_s},
        {"13_sha256_blinded_tau_A_s", g.sha256_blinded_tau_A_s},
        {"14_cholesky_det_sigma_A", {g.cholesky_det_sigma_A}},
        {"15_cholesky_frobenius_err_A", {g.cholesky_frobenius_err_A}},
        {"16_collinearity_r2_regime_A", {g.collinearity_r2_regime_A}},
        {"17_collinearity_r2_regime_B", {g.collinearity_r2_regime_B}},
        {"18_null_fit_matched_A_tau0_s", {g.null_fit_matched_A_tau0_s}},
        {"19_null_fit_matched_A_beta_sc_s", {g.null_fit_matched_A_beta_sc_s}},
        {"20_varpro_h1_A_tau0_s", {g.varpro_h1_A_tau0_s}},
        {"21_varpro_h1_A_vc_mps", {g.varpro_h1_A_vc_mps}},
        {"22_varpro_h1_A_chi2", {g.varpro_h1_A_chi2}},
        {"23_asimov_dchi2_sweep_A", g.asimov_dchi2_sweep_A},
        {"24_asimov_dchi2_sweep_B", g.asimov_dchi2_sweep_B},
        {"25_fibprime_s0_A_dchi2_and_vc", g.fibprime_s0_A_dchi2_and_vc},
        {"26_ckm_V_ud_rest", {g.ckm_V_ud_rest}},
        {"27_ckm_unitarity_residual_rest", {g.ckm_unitarity_residual_rest}}
    };

    double max_rel = 0.0;
    bool all_ok = true;

    std::cout << "==========================================================================\n";
    std::cout << " C++17 GOLDEN FIXTURE PARITY AUDIT (27 DETERMINISTIC ENTRIES, v3.0.0)\n";
    std::cout << "==========================================================================\n";

    for (const auto& kv : calc) {
        const auto it = ref_map.find(kv.first);
        if (it == ref_map.end() || it->second.size() != kv.second.size()) {
            std::cout << "  [FAIL] Missing or size-mismatched key: " << kv.first << "\n";
            all_ok = false;
            continue;
        }
        double entry_err = 0.0;
        for (size_t i = 0U; i < kv.second.size(); ++i) {
            const double e = pair_rel_err(kv.second[i], it->second[i]);
            if (e > entry_err) entry_err = e;
        }
        if (entry_err > max_rel) max_rel = entry_err;
        const bool pass = (entry_err <= tol);
        if (!pass) all_ok = false;
        std::cout << "  [" << (pass ? "PASS" : "FAIL") << "] "
                  << std::left << std::setw(34) << kv.first
                  << " rel_err = " << std::scientific << std::setprecision(3) << entry_err << "\n";
    }

    std::cout << "--------------------------------------------------------------------------\n";
    std::cout << "  max_rel_err = " << std::scientific << std::setprecision(3) << max_rel
              << " (threshold = " << tol << ") -> "
              << (all_ok ? "ALL 27 ENTRIES PASSED" : "PARITY FAILURE") << "\n";
    std::cout << "==========================================================================\n";
    return all_ok;
}

// ============================================================================
// 9. Compiler-Independent Polar Box-Muller Normal Generator & 10,000-Trial MC
// ============================================================================
// Guarantees bit-identical N(0, 1) draws over std::mt19937_64 across
// GCC (libstdc++), Clang (libc++), and MSVC without <random> distribution drift.
struct PortablePolarNormal01 {
    bool has_saved = false;
    double saved = 0.0;

    static inline double uniform01(std::mt19937_64& rng) {
        static constexpr double TWO_POW_64 = 18446744073709551616.0;
        return static_cast<double>(rng()) / TWO_POW_64;
    }

    double operator()(std::mt19937_64& rng) {
        if (has_saved) {
            has_saved = false;
            return saved;
        }
        double x = 0.0;
        double y = 0.0;
        double r2 = 0.0;
        do {
            x = 2.0 * uniform01(rng) - 1.0;
            y = 2.0 * uniform01(rng) - 1.0;
            r2 = x * x + y * y;
        } while (r2 > 1.0 || r2 == 0.0);
        const double mult = std::sqrt(-2.0 * std::log(r2) / r2);
        saved = x * mult;
        has_saved = true;
        return y * mult;
    }
};

static void run_non_nested_mc(int n_trials, const AuditConfig& cfg) {
    const double gamma_T = (cfg.T_A - cfg.T_M) / (cfg.T_A + cfg.T_M);
    const double R_T = gamma_T * gamma_T;

    const int n_dense = 513;
    const double step_vc = (cfg.vc_max_mps - cfg.vc_min_mps) / static_cast<double>(n_dense - 1);
    std::vector<double> vc_dense(static_cast<size_t>(n_dense), 0.0);
    for (int g = 0; g < n_dense; ++g) {
        vc_dense[static_cast<size_t>(g)] = cfg.vc_min_mps + static_cast<double>(g) * step_vc;
    }

    auto run_regime = [&](const std::string& label,
                          const std::vector<double>& vmin,
                          const std::vector<double>& vmax,
                          const std::vector<double>& vcent,
                          const std::vector<double>& sstat,
                          const std::vector<double>& sedge,
                          double sigma_beta_gen,
                          const std::vector<double>& sb_infer_list) {
        const size_t nc = vmin.size();
        const Matrix Sigma = build_covariance(sstat, sedge, cfg.rho_edge);
        const Matrix L = cholesky_lower(Sigma);

        std::vector<double> u(nc, 0.0);
        for (size_t i = 0U; i < nc; ++i) {
            u[i] = (cfg.v_ref_mps / vcent[i]) - 1.0;
        }
        const std::vector<double> ones(nc, 1.0);
        const auto ow = forward_substitute(L, ones);
        const auto uw = forward_substitute(L, u);

        const auto g_true = compute_dwell_gains(
            vmin, vmax, cfg.vc_benchmark_mps, R_T, ScheduleType::Canonical5Mode, cfg
        );
        const auto gw_true = forward_substitute(L, g_true);

        std::vector<std::vector<double>> gw_grid(static_cast<size_t>(n_dense));
        std::vector<double> gg_grid(static_cast<size_t>(n_dense), 0.0);
        std::vector<double> gu_grid(static_cast<size_t>(n_dense), 0.0);
        for (int g = 0; g < n_dense; ++g) {
            const size_t idx = static_cast<size_t>(g);
            const auto gv = compute_dwell_gains(
                vmin, vmax, vc_dense[idx], R_T, ScheduleType::Canonical5Mode, cfg
            );
            gw_grid[idx] = forward_substitute(L, gv);
            gg_grid[idx] = dot_vec(gw_grid[idx], gw_grid[idx]);
            gu_grid[idx] = dot_vec(gw_grid[idx], uw);
        }

        std::mt19937_64 rng(cfg.rng_seed);
        PortablePolarNormal01 norm01;

        std::vector<std::vector<double>> yw_h0(static_cast<size_t>(n_trials), std::vector<double>(nc, 0.0));
        std::vector<std::vector<double>> yw_h1(static_cast<size_t>(n_trials), std::vector<double>(nc, 0.0));

        for (int r = 0; r < n_trials; ++r) {
            const size_t ri = static_cast<size_t>(r);
            const double beta_draw = sigma_beta_gen * norm01(rng);
            for (size_t i = 0U; i < nc; ++i) {
                const double z0 = norm01(rng);
                const double z1 = norm01(rng);
                yw_h0[ri][i] = cfg.tau_0_s * ow[i] + beta_draw * uw[i] + z0;
                yw_h1[ri][i] = cfg.tau_0_s * gw_true[i] + beta_draw * uw[i] + z1;
            }
        }

        const double oo = dot_vec(ow, ow);
        const double ou = dot_vec(ow, uw);
        const double uu = dot_vec(uw, uw);

        for (double sb : sb_infer_list) {
            auto min_h1_chi2 = [&](const std::vector<double>& yw) -> double {
                const double yy = dot_vec(yw, yw);
                const double uy = dot_vec(uw, yw);
                double best = 1.0e300;
                if (sb <= 0.0) {
                    for (size_t g = 0U; g < static_cast<size_t>(n_dense); ++g) {
                        const double gy = dot_vec(gw_grid[g], yw);
                        const double c2 = yy - (gy * gy) / gg_grid[g];
                        if (c2 < best) best = c2;
                    }
                } else {
                    const double uup = uu + 1.0 / (sb * sb);
                    for (size_t g = 0U; g < static_cast<size_t>(n_dense); ++g) {
                        const double gy = dot_vec(gw_grid[g], yw);
                        const double gu = gu_grid[g];
                        const double gg = gg_grid[g];
                        const double det = gg * uup - gu * gu;
                        const double quad = (uup * gy * gy - 2.0 * gu * gy * uy + gg * uy * uy) / det;
                        const double c2 = yy - quad;
                        if (c2 < best) best = c2;
                    }
                }
                return best;
            };

            auto h0_chi2 = [&](const std::vector<double>& yw) -> double {
                const double yy = dot_vec(yw, yw);
                const double oy = dot_vec(ow, yw);
                if (sb <= 0.0) {
                    return yy - (oy * oy) / oo;
                }
                const double uy = dot_vec(uw, yw);
                const double uup = uu + 1.0 / (sb * sb);
                const double det = oo * uup - ou * ou;
                const double quad = (uup * oy * oy - 2.0 * ou * oy * uy + oo * uy * uy) / det;
                return yy - quad;
            };

            std::vector<double> dc0(static_cast<size_t>(n_trials), 0.0);
            std::vector<double> dc1(static_cast<size_t>(n_trials), 0.0);
            int fpr_cnt = 0;
            for (int r = 0; r < n_trials; ++r) {
                const size_t ri = static_cast<size_t>(r);
                dc0[ri] = h0_chi2(yw_h0[ri]) - min_h1_chi2(yw_h0[ri]);
                dc1[ri] = h0_chi2(yw_h1[ri]) - min_h1_chi2(yw_h1[ri]);
                if (dc0[ri] >= 6.63) ++fpr_cnt;
            }
            std::sort(dc0.begin(), dc0.end());
            const double c95 = dc0[static_cast<size_t>(0.95 * static_cast<double>(n_trials))];
            const double c99 = dc0[static_cast<size_t>(0.99 * static_cast<double>(n_trials))];

            int p95_cnt = 0;
            int p99_cnt = 0;
            for (double v1 : dc1) {
                if (v1 >= c95) ++p95_cnt;
                if (v1 >= c99) ++p99_cnt;
            }

            std::cout << "  " << label
                      << " (gen=" << std::fixed << std::setprecision(2) << sigma_beta_gen
                      << " s, fit=" << sb << " s)"
                      << " | FPR@6.63=" << std::setprecision(1)
                      << (100.0 * static_cast<double>(fpr_cnt) / static_cast<double>(n_trials)) << "%"
                      << " | crit95=" << std::setprecision(2) << c95
                      << " | crit99=" << c99
                      << " | P95=" << std::setprecision(1)
                      << (100.0 * static_cast<double>(p95_cnt) / static_cast<double>(n_trials)) << "%"
                      << " | P99="
                      << (100.0 * static_cast<double>(p99_cnt) / static_cast<double>(n_trials)) << "%\n";
        }
    };

    std::cout << "\n[MONTE CARLO] 2-WAY NON-NESTED NULL CALIBRATION (N_MC = " << n_trials
              << ", rng_seed = " << cfg.rng_seed << ")\n";
    run_regime(
        "Regime (A)", cfg.v_min_A, cfg.v_max_A, cfg.v_cent_A,
        cfg.sigma_stat_A, cfg.sigma_edge_A,
        cfg.sigma_beta_matched_s, {0.0, cfg.sigma_beta_matched_s}
    );

    std::vector<double> v_min_B = {cfg.b0_v_min};
    std::vector<double> v_max_B = {cfg.b0_v_max};
    std::vector<double> v_cent_B = {cfg.b0_v_cent};
    std::vector<double> sig_stat_B = {cfg.b0_sigma_stat};
    std::vector<double> sig_edge_B = {cfg.b0_sigma_edge};
    const double sdiv = std::sqrt(cfg.regime_B_lum_scale);
    for (size_t i = 0U; i < cfg.v_min_A.size(); ++i) {
        v_min_B.push_back(cfg.v_min_A[i]);
        v_max_B.push_back(cfg.v_max_A[i]);
        v_cent_B.push_back(cfg.v_cent_A[i]);
        sig_stat_B.push_back(cfg.sigma_stat_A[i] / sdiv);
        sig_edge_B.push_back(cfg.sigma_edge_A[i] / cfg.regime_B_edge_divisor);
    }
    run_regime(
        "Regime (B)", v_min_B, v_max_B, v_cent_B,
        sig_stat_B, sig_edge_B,
        cfg.sigma_beta_matched_s, {0.0, cfg.sigma_beta_matched_s}
    );
    run_regime(
        "Regime (B)", v_min_B, v_max_B, v_cent_B,
        sig_stat_B, sig_edge_B,
        0.25, {0.25}
    );
}

static void print_summary(const AuditConfig& cfg, const GoldenFixture27& g) {
    std::cout << std::fixed;
    std::cout << "==========================================================================\n";
    std::cout << " J-PARC MLF BL05 VELOCITY-STRATIFIED & SPACE-CHARGE AUDIT ENGINE v3.0.0\n";
    std::cout << "==========================================================================\n";
    std::cout << "  Gamma_T = " << std::setprecision(9) << g.gamma_T
              << " | R_T = " << std::scientific << std::setprecision(7) << g.R_T << std::fixed
              << " | tau_0 = " << std::setprecision(2) << cfg.tau_0_s << " s"
              << " -> tau_inf = " << std::setprecision(4) << g.tau_inf_s << " s\n";
    std::cout << "  Banach ToF: G_max = " << std::setprecision(6) << g.G_max
              << " | |g'(v)|_nom = " << std::scientific << std::setprecision(4) << g.nominal_g_prime_max
              << " | kappa_guard = " << g.guard_kappa_max << std::fixed << "\n";
    std::cout << "  Collinearity R^2(1/v): Regime (A) = " << std::setprecision(4) << g.collinearity_r2_regime_A
              << " | Regime (B) = " << g.collinearity_r2_regime_B << "\n";
    std::cout << "  Matched H_0 Fit (A)  : tau_0 = " << std::setprecision(2) << g.null_fit_matched_A_tau0_s
              << " s, beta_sc = " << g.null_fit_matched_A_beta_sc_s << " s\n";
    std::cout << "  VarPro H_1 Fit (A)   : tau_0 = " << std::setprecision(2) << g.varpro_h1_A_tau0_s
              << " s, v_c = " << g.varpro_h1_A_vc_mps << " m/s, chi^2 = "
              << std::scientific << std::setprecision(2) << g.varpro_h1_A_chi2 << std::fixed << "\n";
    std::cout << "  Table 2 Sweep (A)    : ";
    for (size_t i = 0U; i < g.asimov_dchi2_sweep_A.size(); ++i) {
        if (i > 0U) std::cout << ", ";
        std::cout << std::setprecision(2) << g.asimov_dchi2_sweep_A[i];
    }
    std::cout << "\n  Table 2 Sweep (B)    : ";
    for (size_t i = 0U; i < g.asimov_dchi2_sweep_B.size(); ++i) {
        if (i > 0U) std::cout << ", ";
        std::cout << std::setprecision(2) << g.asimov_dchi2_sweep_B[i];
    }
    std::cout << "\n  Fib-Prime (s=0) (A)  : Delta_chi^2 = " << std::setprecision(2)
              << g.fibprime_s0_A_dchi2_and_vc[0]
              << ", v_c = " << g.fibprime_s0_A_dchi2_and_vc[1] << " m/s\n";
    std::cout << "  CKM Rest Limit       : |V_ud|_0 = " << std::setprecision(5) << g.ckm_V_ud_rest
              << ", Delta_CKM = " << g.ckm_unitarity_residual_rest << "\n";
    std::cout << "==========================================================================\n";
}

} // namespace bl05

int main(int argc, char** argv) {
    try {
        std::string config_path;
        std::string write_golden_path;
        std::string verify_golden_path;
        bool run_mc = false;
        int mc_trials = 0;

        for (int i = 1; i < argc; ++i) {
            const std::string arg = argv[i];
            if (arg == "--config" && (i + 1) < argc) {
                config_path = argv[++i];
            } else if (arg == "--write-golden" && (i + 1) < argc) {
                write_golden_path = argv[++i];
            } else if (arg == "--verify-golden" && (i + 1) < argc) {
                verify_golden_path = argv[++i];
            } else if (arg == "--run-mc") {
                run_mc = true;
                if ((i + 1) < argc && argv[i + 1][0] != '-') {
                    mc_trials = std::stoi(argv[++i]);
                }
            }
        }

        bl05::AuditConfig cfg;
        if (!config_path.empty()) {
            cfg = bl05::load_ini_config(config_path);
        } else {
            std::ifstream probe("bl05_audit_config.ini");
            if (probe.good()) {
                probe.close();
                cfg = bl05::load_ini_config("bl05_audit_config.ini");
            } else {
                std::ifstream probe_txt("bl05_audit_config.ini.txt");
                if (probe_txt.good()) {
                    probe_txt.close();
                    cfg = bl05::load_ini_config("bl05_audit_config.ini.txt");
                }
            }
        }

        const bl05::GoldenFixture27 golden = bl05::evaluate_golden_27(cfg);

        // Self-test Banach single-event ToF closure
        const double v_test = 620.0;
        const double dt_raw = (cfg.L_tof_m / v_test) +
            cfg.eta_sc_nominal_s * (cfg.v_ref_mps / v_test) * golden.G_max;
        const auto tof_res = bl05::solve_banach_tof(dt_raw, cfg.y_0_m, cfg.eta_sc_nominal_s, cfg);
        if (tof_res.rejected_floor || std::abs(tof_res.v_mps - v_test) > 1.0e-12) {
            std::cerr << "Banach ToF single-event closure self-test failed!\n";
            return 2;
        }

        if (!write_golden_path.empty()) {
            bl05::write_golden_json(write_golden_path, golden);
            std::cout << "[OK] Wrote 27-entry golden fixture to " << write_golden_path << "\n";
        }

        if (!verify_golden_path.empty()) {
            const bool ok = bl05::verify_against_golden(golden, verify_golden_path, cfg.parity_rel_tol);
            if (!ok) {
                return 1;
            }
        } else {
            bl05::print_summary(cfg, golden);
        }

        if (run_mc) {
            const int trials = (mc_trials > 0) ? mc_trials : cfg.default_trials;
            bl05::run_non_nested_mc(trials, cfg);
        }

        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "[ERROR] " << ex.what() << "\n";
        return 1;
    }
}
