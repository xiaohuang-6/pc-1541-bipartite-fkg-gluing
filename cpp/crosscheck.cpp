#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

// Zero-dependency ISO C++17 independent cross-check for PC-1541 (Theorems 1-6).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o /tmp/pc1541_cc

using i128 = __int128_t;
using i64 = int64_t;
using u32 = uint32_t;

static std::string to_str(i128 v) {
    if (v == 0) return "0";
    bool neg = v < 0;
    if (neg) v = -v;
    std::string s;
    while (v > 0) { s.push_back((char)('0' + (int)(v % 10))); v /= 10; }
    if (neg) s.push_back('-');
    std::reverse(s.begin(), s.end());
    return s;
}

static int popc(u32 x) { return __builtin_popcount(x); }

// Exact integer distribution wA[mask] for proper q-colorings (multiplicity m_e)
static std::vector<i128> exact_wA(int A, const std::vector<std::pair<u32, int>>& edges, int q) {
    std::vector<i128> w(1u << A, 0);
    int total = 1;
    for (int i = 0; i < A; ++i) total *= q;
    int a[8] = {0};
    for (int code = 0; code < total; ++code) {
        int tmp = code;
        u32 mask = 0;
        for (int i = 0; i < A; ++i) {
            int c = tmp % q;
            tmp /= q;
            a[i] = c;
            if (c == 0) mask |= (1u << i);
        }
        i128 wt = 1;
        for (const auto& [nb, mult] : edges) {
            u32 cm = 0;
            u32 t = nb;
            while (t) {
                int i = __builtin_ctz(t);
                t &= t - 1;
                cm |= (1u << a[i]);
            }
            int k = popc(cm);
            if (k >= q) { wt = 0; break; }
            for (int m = 0; m < mult; ++m) wt *= (i128)(q - k);
        }
        w[mask] += wt;
    }
    return w;
}

// Exact integer weights for uniform coupling w = 1/2 (beta = ln 2), scaled by prod 2^{|nb|}
static std::vector<i128> exact_wA_whalf(int A, const std::vector<u32>& nbs, int q) {
    std::vector<i128> w(1u << A, 0);
    int total = 1;
    for (int i = 0; i < A; ++i) total *= q;
    int a[8] = {0};
    for (int code = 0; code < total; ++code) {
        int tmp = code;
        u32 mask = 0;
        for (int i = 0; i < A; ++i) {
            int c = tmp % q;
            tmp /= q;
            a[i] = c;
            if (c == 0) mask |= (1u << i);
        }
        i128 wt = 1;
        for (u32 nb : nbs) {
            std::array<int, 16> cnt{};
            int deg = popc(nb);
            u32 t = nb;
            while (t) {
                int i = __builtin_ctz(t);
                t &= t - 1;
                cnt[a[i]]++;
            }
            i128 fac = 0;
            for (int c = 0; c < q; ++c) fac += (i128(1) << (deg - cnt[c]));
            wt *= fac;
        }
        w[mask] += wt;
    }
    return w;
}

// Minimum FKG lattice defect w(s|t)*w(s&t) - w(s)*w(t) over incomparable (s, t)
static i128 min_fkg_defect(const std::vector<i128>& w, u32* bs = nullptr, u32* bt = nullptr) {
    int S = (int)w.size();
    bool init = false;
    i128 mn = 0;
    for (int s = 0; s < S; ++s) {
        for (int t = s + 1; t < S; ++t) {
            if ((s & t) == s || (s & t) == t) continue;
            i128 d = w[s | t] * w[s & t] - w[s] * w[t];
            if (!init || d < mn) {
                init = true;
                mn = d;
                if (bs) *bs = (u32)s;
                if (bt) *bt = (u32)t;
            }
        }
    }
    return mn;
}

static i128 sum_vec(const std::vector<i128>& w) {
    i128 Z = 0;
    for (i128 x : w) Z += x;
    return Z;
}

// Exact positive-temperature weights for w = p/q_w (rational)
static double min_fkg_pos_temp(int A, const std::vector<std::pair<u32, int>>& edges, int q, double wv) {
    int S = 1 << A;
    std::vector<double> w(S, 0.0);
    int total = 1;
    for (int i = 0; i < A; ++i) total *= q;
    int a[8] = {0};
    for (int code = 0; code < total; ++code) {
        int tmp = code;
        u32 mask = 0;
        for (int i = 0; i < A; ++i) {
            int c = tmp % q;
            tmp /= q;
            a[i] = c;
            if (c == 0) mask |= (1u << i);
        }
        double wt = 1.0;
        for (const auto& [nb, mult] : edges) {
            std::array<int, 16> cnt{};
            u32 t = nb;
            while (t) {
                int i = __builtin_ctz(t);
                t &= t - 1;
                cnt[a[i]]++;
            }
            double fac = 0.0;
            for (int c = 0; c < q; ++c) fac += std::pow(wv, cnt[c]);
            for (int m = 0; m < mult; ++m) wt *= fac;
        }
        w[mask] += wt;
    }
    double Z = 0.0;
    for (double x : w) Z += x;
    double mn = 1e30;
    for (int s = 0; s < S; ++s)
        for (int t = s + 1; t < S; ++t) {
            if ((s & t) == s || (s & t) == t) continue;
            double d = (w[s | t] * w[s & t] - w[s] * w[t]) / (Z * Z);
            if (d < mn) mn = d;
        }
    return mn;
}

// Verify Theorem 1 pointwise FK identity for arbitrary R, x, y
static int num_comps(int n, const std::vector<std::pair<int, int>>& es) {
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    auto find = [&](int x) {
        while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
        return x;
    };
    for (auto [u, v] : es) {
        int pu = find(u), pv = find(v);
        if (pu != pv) p[pu] = pv;
    }
    int c = 0;
    for (int i = 0; i < n; ++i) if (find(i) == i) c++;
    return c;
}

static i128 ipow(i128 b, int e) {
    i128 r = 1;
    for (int i = 0; i < e; ++i) r *= b;
    return r;
}

int main() {
    // T1: deg_B <= 2 exact FKG checks + pointwise FK identity + pos-temp
    i128 t1_k4_q3 = min_fkg_defect(exact_wA(4, {{3,1},{5,1},{6,1},{9,1},{10,1},{12,1}}, 3));
    i128 t1_k4_q4 = min_fkg_defect(exact_wA(4, {{3,1},{5,1},{6,1},{9,1},{10,1},{12,1}}, 4));
    i128 t1_k4m_q4 = min_fkg_defect(exact_wA(4, {{3,2},{5,1},{9,3},{6,1},{10,2},{12,1}}, 4));
    i128 t1_c6_q3 = min_fkg_defect(exact_wA(3, {{3,1},{5,1},{6,1}}, 3));
    i128 t1_c8_q3 = min_fkg_defect(exact_wA(4, {{3,1},{6,1},{12,1},{9,1}}, 3));
    // Pointwise FK test on R={0,1,2,3} (4-cycle + chord), x=4, y=5, r=3 (q=4)
    int r = 3;
    std::vector<std::pair<int, int>> eR = {{0,1},{1,2},{2,3},{3,0},{0,2}};
    std::vector<int> nx = {0, 1, 2}, ny = {1, 2, 3};
    std::vector<i128> lx = {2, 3, 2}, ly = {4, 2, 3};
    int fk_states = 0;
    i128 fk_min_gap = -1;
    for (int sR = 0; sR < (1 << (int)eR.size()); ++sR) {
        std::vector<std::pair<int, int>> curR;
        for (size_t i = 0; i < eR.size(); ++i) if ((sR >> i) & 1) curR.push_back(eR[i]);
        int kR = num_comps(4, curR);
        // Scale Ax, Ay by r^kR and Axy by r^kR so all exponents are strictly positive integers:
        //   r^kR * Axy >= (r^kR * Ax) * (r^kR * Ay)  <=>  Axy >= Ax * Ay!
        i128 AxS = 0, AyS = 0, AxyS = 0;
        for (int sx = 0; sx < 8; ++sx) {
            auto ex = curR; i128 wx = 1;
            for (int i = 0; i < 3; ++i) if ((sx >> i) & 1) { ex.push_back({nx[i], 4}); wx *= (lx[i] - 1); }
            AxS += wx * ipow(r, num_comps(5, ex));
        }
        for (int sy = 0; sy < 8; ++sy) {
            auto ey = curR; i128 wy = 1;
            for (int i = 0; i < 3; ++i) if ((sy >> i) & 1) { ey.push_back({ny[i], 4}); wy *= (ly[i] - 1); }
            AyS += wy * ipow(r, num_comps(5, ey));
        }
        for (int sx = 0; sx < 8; ++sx) {
            for (int sy = 0; sy < 8; ++sy) {
                auto exy = curR; i128 wxy = 1;
                for (int i = 0; i < 3; ++i) if ((sx >> i) & 1) { exy.push_back({nx[i], 4}); wxy *= (lx[i] - 1); }
                for (int i = 0; i < 3; ++i) if ((sy >> i) & 1) { exy.push_back({ny[i], 5}); wxy *= (ly[i] - 1); }
                AxyS += wxy * ipow(r, num_comps(6, exy));
            }
        }
        i128 gap = AxyS * ipow(r, kR) - AxS * AyS;
        if (fk_min_gap < 0 || gap < fk_min_gap) fk_min_gap = gap;
        if (gap < 0) return 2;
        fk_states++;
    }
    double t1_pt = min_fkg_pos_temp(4, {{3,2},{5,1},{6,1},{9,1},{10,2},{12,1}}, 4, 0.35);
    if (t1_k4_q3 < 0 || t1_k4_q4 < 0 || t1_k4m_q4 < 0 || t1_c6_q3 < 0 || t1_c8_q3 < 0 || t1_pt < -1e-15) return 3;

    // T2: |A|=3 arbitrary B, mults up to 3, q=3,4,5 + pos-temp
    i128 t2_q3 = min_fkg_defect(exact_wA(3, {{3,2},{5,1},{6,3},{7,2}}, 3));
    i128 t2_q4 = min_fkg_defect(exact_wA(3, {{3,2},{5,1},{6,3},{7,2}}, 4));
    i128 t2_q5 = min_fkg_defect(exact_wA(3, {{3,2},{5,1},{6,3},{7,2}}, 5));
    double t2_pt_q3 = min_fkg_pos_temp(3, {{3,2},{5,1},{6,3},{7,2}}, 3, 0.4);
    double t2_pt_q4 = min_fkg_pos_temp(3, {{3,1},{5,2},{6,1},{7,3}}, 4, 0.6);
    if (t2_q3 < 0 || t2_q4 < 0 || t2_q5 < 0 || t2_pt_q3 < -1e-15 || t2_pt_q4 < -1e-15) return 4;

    // T3: Laminar FKG exact integer check (incl. non-biclique q=4 example from #12371!)
    i128 t3_lam4 = min_fkg_defect(exact_wA(4, {{15,2},{3,2},{12,1}}, 4));
    i128 t3_lam5 = min_fkg_defect(exact_wA(5, {{31,2},{3,1},{12,1}}, 4));
    i128 t3_lam_deep = min_fkg_defect(exact_wA(5, {{31,1},{7,2},{3,1},{24,1}}, 3));
    if (t3_lam4 < 0 || t3_lam5 < 0 || t3_lam_deep < 0) return 5;

    // T4: Glued multi-class blocks: K_3-subdiv (A={0,1,2}) glued at vertex 2 to laminar (A={2,3,4,5}, B={(2,3,4,5),(2,3),(4,5)}) at q=4!
    auto w_t4_block = exact_wA(6, {{3,1},{5,1},{6,1}, {60,1},{12,1},{48,1}}, 4);
    i128 t4_min_fkg = min_fkg_defect(w_t4_block);
    // Also glue K_3-subdiv (deg_B=2) to |A|=3 arbitrary-B block at vertex 2, q=4:
    auto w_t4_mix = exact_wA(5, {{3,1},{5,1},{6,1}, {28,1},{12,2},{20,1}}, 4);
    i128 t4_mix_fkg = min_fkg_defect(w_t4_mix);
    // Lemma 4.1 (finite-beta biclique) + finite-beta gluing at w = 1/2, q = 3 (exact scaled __int128):
    auto w_k42_h = exact_wA_whalf(4, {15u, 15u}, 3);
    i128 t4_k42_h_Z = sum_vec(w_k42_h);
    i128 t4_k42_h_fkg = min_fkg_defect(w_k42_h);
    auto w_b2_h = exact_wA_whalf(3, {3u, 5u, 6u, 7u}, 3);
    auto w_glu_h = exact_wA_whalf(6, {15u, 15u, 24u, 40u, 48u, 56u}, 3);
    for (int m = 0; m < 64; ++m) {
        i128 denom = ((m >> 3) & 1) ? 1 : 2;
        if (w_glu_h[m] * denom != w_k42_h[m & 15] * w_b2_h[(m >> 3) & 7]) return 14;
    }
    i128 t4_glu_h_Z = sum_vec(w_glu_h);
    i128 t4_glu_h_fkg = min_fkg_defect(w_glu_h);
    double t4_k43_pt = min_fkg_pos_temp(4, {{15, 3}}, 4, 0.35);
    if (t4_min_fkg < 0 || t4_mix_fkg < 0 || t4_k42_h_fkg < 0 || t4_glu_h_fkg < 0 || t4_k43_pt < -1e-15) return 6;

    // T5: Exact G7 and Dreidel checks for q=3,4,5 + exhaustive V<=6 q=3 check!
    i128 g7_q3 = 0, g7_q4 = 0, g7_q5 = 0;
    {
        auto w3 = exact_wA(4, {{3,1},{5,1},{14,1}}, 3);
        g7_q3 = w3[9] * w3[0] - w3[1] * w3[8];
        auto w4 = exact_wA(4, {{3,1},{5,1},{14,1}}, 4);
        g7_q4 = w4[9] * w4[0] - w4[1] * w4[8];
        auto w5 = exact_wA(4, {{3,1},{5,1},{14,1}}, 5);
        g7_q5 = w5[9] * w5[0] - w5[1] * w5[8];
        if (g7_q3 != -8 || g7_q4 != -216 || g7_q5 != -1728) return 7;
    }
    // Dreidel 9v: A=[u=0,v=1,w=2,a1=3,a2=4], B=[(0,3,4)=25, (3,1,2)=14, (4,1,2)=22, (1,2)=6]
    i128 dr_q3_Z = 0, dr_q3_num = 0, dr_q4_num = 0;
    {
        auto compute_dr = [](int q, i128& Zout) {
            auto w = exact_wA(5, {{25,1},{14,1},{22,1},{6,1}}, q);
            Zout = sum_vec(w);
            i128 p_uv = 0, p_v = 0, p_uvw = 0, p_vw = 0;
            for (int m = 0; m < 32; ++m) {
                if ((m & 2) == 2) { p_v += w[m]; if ((m & 1) == 1) p_uv += w[m]; }
                if ((m & 6) == 6) { p_vw += w[m]; if ((m & 1) == 1) p_uvw += w[m]; }
            }
            return p_uvw * p_v - p_uv * p_vw;
        };
        i128 Z4 = 0;
        dr_q3_num = compute_dr(3, dr_q3_Z);
        dr_q4_num = compute_dr(4, Z4);
        if (dr_q3_Z != 336 || dr_q3_num != -16 || dr_q4_num != -1296) return 8;
    }
    // Exhaustive simple bipartite V<=6 FKG check at q=3 (A=3,B=3; A=4,B=2)
    int v6_viols = 0;
    for (auto [A, B] : std::vector<std::pair<int,int>>{{3,3},{4,2}}) {
        std::vector<u32> pool;
        for (u32 m = 1; m < (1u << A); ++m) if (popc(m) >= 2) pool.push_back(m);
        int P = (int)pool.size();
        std::vector<int> idx(B);
        std::iota(idx.begin(), idx.end(), 0);
        while (true) {
            std::vector<std::pair<u32,int>> es;
            for (int i = 0; i < B; ++i) es.push_back({pool[idx[i]], 1});
            auto w = exact_wA(A, es, 3);
            if (min_fkg_defect(w) < 0) v6_viols++;
            int pos = B - 1;
            while (pos >= 0 && idx[pos] == P - B + pos) pos--;
            if (pos < 0) break;
            idx[pos]++;
            for (int i = pos + 1; i < B; ++i) idx[i] = idx[i - 1] + 1;
        }
    }
    if (v6_viols != 0) return 9;

    // T6: Exact path P_9 (4 A-vertices, gap k=1) 4-point numerator & C_8 4-point
    auto w_p7 = exact_wA(4, {{3,1},{6,1},{12,1}}, 3);
    i128 Zp3 = sum_vec(w_p7);
    i128 p1234 = w_p7[15];
    i128 p12 = w_p7[3] + w_p7[7] + w_p7[11] + w_p7[15];
    i128 p34 = w_p7[12] + w_p7[13] + w_p7[14] + w_p7[15];
    // exact formula: 1 / (q^2 * (q-1)^3) => for q=3: 1 / (9 * 8) = 1 / 72
    if (p1234 * Zp3 - p12 * p34 != (Zp3 * Zp3) / 72) return 10;
    auto w_p7_q4 = exact_wA(4, {{3,1},{6,1},{12,1}}, 4);
    i128 Zp4 = sum_vec(w_p7_q4);
    i128 q4_1234 = w_p7_q4[15];
    i128 q4_12 = w_p7_q4[3] + w_p7_q4[7] + w_p7_q4[11] + w_p7_q4[15];
    i128 q4_34 = w_p7_q4[12] + w_p7_q4[13] + w_p7_q4[14] + w_p7_q4[15];
    // for q=4: 1 / (16 * 27) = 1 / 432
    if (q4_1234 * Zp4 - q4_12 * q4_34 != (Zp4 * Zp4) / 432) return 11;

    // G8 (8v): A=[0,1,2,3,4], B=[(0,2,4)=21, (1,3,4)=26, (0,1,2)=7], obs=(0,2,3)
    i128 g8_q3_Z = 0, g8_q3_num = 0, g8_q4_num = 0;
    {
        auto compute_g8 = [](int q, i128& Zout) {
            auto w = exact_wA(5, {{21,1},{26,1},{7,1}}, q);
            Zout = sum_vec(w);
            i128 p_uv = 0, p_v = 0, p_uvw = 0, p_vw = 0;
            for (int m = 0; m < 32; ++m) {
                if ((m & 4) == 4) { p_v += w[m]; if ((m & 1) == 1) p_uv += w[m]; }
                if ((m & 12) == 12) { p_vw += w[m]; if ((m & 1) == 1) p_uvw += w[m]; }
            }
            return p_uvw * p_v - p_uv * p_vw;
        };
        i128 Z4 = 0;
        g8_q3_num = compute_g8(3, g8_q3_Z);
        g8_q4_num = compute_g8(4, Z4);
        if (g8_q3_Z != 204 || g8_q3_num != -8 || g8_q4_num != -216) return 12;
    }
    // T6 NAE no-go exact checks: q=3 (2 triples {0,1,2},{1,2,3}, wt (r,1,0)) and q=4 ({0,1,2,3}, wt (w1,w2,1,0))
    auto nae_q3 = [](i128 r) {
        std::vector<i128> w(16, 0);
        for (int code = 0; code < 81; ++code) {
            int t = code, a[4]; u32 mk = 0;
            for (int i = 0; i < 4; ++i) { a[i] = t % 3; t /= 3; if (a[i] == 0) mk |= (1u << i); }
            int k1 = popc((1u<<a[0])|(1u<<a[1])|(1u<<a[2]));
            int k2 = popc((1u<<a[1])|(1u<<a[2])|(1u<<a[3]));
            if (k1 == 3 || k2 == 3) continue;
            w[mk] += (k1 == 1 ? r : (i128)1) * (k2 == 1 ? r : (i128)1);
        }
        i128 Z = sum_vec(w), p1 = 0, p2 = 0;
        for (int m = 0; m < 16; ++m) { if ((m & 6) == 6) p1 += w[m]; if ((m & 9) == 9) p2 += w[m]; }
        return Z * w[15] - p1 * p2;
    };
    auto nae_q4 = [](i128 w1, i128 w2) {
        std::vector<i128> w(16, 0);
        for (int code = 0; code < 256; ++code) {
            int t = code, a[4]; u32 mk = 0; u32 cm = 0;
            for (int i = 0; i < 4; ++i) { a[i] = t % 4; t /= 4; cm |= (1u << a[i]); if (a[i] == 0) mk |= (1u << i); }
            int k = popc(cm);
            if (k == 4) continue;
            w[mk] += (k == 1 ? w1 : (k == 2 ? w2 : (i128)1));
        }
        i128 Z = sum_vec(w), p1 = 0, p2 = 0;
        for (int m = 0; m < 16; ++m) { if ((m & 3) == 3) p1 += w[m]; if ((m & 12) == 12) p2 += w[m]; }
        return Z * w[15] - p1 * p2;
    };
    i128 nae3_r1 = nae_q3(1), nae3_r2 = nae_q3(2), nae4_11 = nae_q4(1, 1), nae4_32 = nae_q4(3, 2);
    if (nae3_r1 != -12 || nae3_r2 != 128 || nae4_11 != -24 || nae4_32 != 243) return 13;

    // Emit structured JSON line
    std::cout << std::setprecision(15) << "{"
              << "\"t1_k4_q3\":" << to_str(t1_k4_q3)
              << ",\"t1_k4_q4\":" << to_str(t1_k4_q4)
              << ",\"t1_k4m_q4\":" << to_str(t1_k4m_q4)
              << ",\"t1_c6_q3\":" << to_str(t1_c6_q3)
              << ",\"t1_c8_q3\":" << to_str(t1_c8_q3)
              << ",\"t1_fk_states\":" << fk_states
              << ",\"t1_fk_min_gap\":" << to_str(fk_min_gap)
              << ",\"t1_pt_k4m_q4_min_fkg\":" << t1_pt
              << ",\"t2_q3\":" << to_str(t2_q3)
              << ",\"t2_q4\":" << to_str(t2_q4)
              << ",\"t2_q5\":" << to_str(t2_q5)
              << ",\"t2_pt_q3\":" << t2_pt_q3
              << ",\"t2_pt_q4\":" << t2_pt_q4
              << ",\"t3_lam4\":" << to_str(t3_lam4)
              << ",\"t3_lam5\":" << to_str(t3_lam5)
              << ",\"t3_lam_deep\":" << to_str(t3_lam_deep)
              << ",\"t4_lam_plus_k3\":" << to_str(t4_min_fkg)
              << ",\"t4_a3_plus_k3\":" << to_str(t4_mix_fkg)
              << ",\"t4_biclique_k42_q3_whalf_Z\":" << to_str(t4_k42_h_Z)
              << ",\"t4_biclique_k42_q3_whalf_min_fkg\":" << to_str(t4_k42_h_fkg)
              << ",\"t4_biclique_plus_a3_q3_whalf_Z\":" << to_str(t4_glu_h_Z)
              << ",\"t4_biclique_plus_a3_q3_whalf_min_fkg\":" << to_str(t4_glu_h_fkg)
              << ",\"t4_k43_q4_w035_min_fkg\":" << t4_k43_pt
              << ",\"t5_g7_q3\":" << to_str(g7_q3)
              << ",\"t5_g7_q4\":" << to_str(g7_q4)
              << ",\"t5_g7_q5\":" << to_str(g7_q5)
              << ",\"t5_g8_q3_Z\":" << to_str(g8_q3_Z)
              << ",\"t5_g8_q3_num\":" << to_str(g8_q3_num)
              << ",\"t5_g8_q4_num\":" << to_str(g8_q4_num)
              << ",\"t5_dr_q3_Z\":" << to_str(dr_q3_Z)
              << ",\"t5_dr_q3_num\":" << to_str(dr_q3_num)
              << ",\"t5_dr_q4_num\":" << to_str(dr_q4_num)
              << ",\"t5_v6_q3_viols\":" << v6_viols
              << ",\"t6_nae3_r1\":" << to_str(nae3_r1)
              << ",\"t6_nae3_r2\":" << to_str(nae3_r2)
              << ",\"t6_nae4_11\":" << to_str(nae4_11)
              << ",\"t6_nae4_32\":" << to_str(nae4_32)
              << ",\"t6_p7_q3_Z\":" << to_str(Zp3)
              << ",\"t6_p7_q4_Z\":" << to_str(Zp4)
              << ",\"status\":\"PASS\"}\n";
    return 0;
}
