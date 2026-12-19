// SPDX-License-Identifier: MIT
// Independent Zero-Shared-Code Spectral-Kemeny Double Braess Census (n = 4..16)
// Method: Jordan Unicentroid/Bicentroid Canonical Bijection + O(k) Moment Kemeny Formula
//         + 80-bit Extended-Precision (long double) Householder-QL Normalized Laplacian Solver.
// Cost: 0.0000 USD. Zero ASCII-36 characters.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

struct RootedTree {
    int size;
    std::vector<int> children;
    std::vector<std::pair<int, int>> edges;
};

static std::vector<RootedTree> g_rooted;
static std::vector<std::vector<int>> g_by_size;

static void gen_canonical_child_tuples(
    int rem_size,
    int last_id,
    std::vector<int>& current,
    std::vector<std::vector<int>>& out
) {
    if (rem_size == 0) {
        out.push_back(current);
        return;
    }
    for (int id = last_id; id >= 0; --id) {
        int sz = g_rooted[id].size;
        if (sz > rem_size) continue;
        current.push_back(id);
        gen_canonical_child_tuples(rem_size - sz, id, current, out);
        current.pop_back();
    }
}

static void build_rooted_up_to(int max_sz) {
    g_rooted.clear();
    g_by_size.assign(max_sz + 1, {});
    RootedTree r1;
    r1.size = 1;
    g_rooted.push_back(r1);
    g_by_size[1].push_back(0);

    for (int sz = 2; sz <= max_sz; ++sz) {
        int max_prev_id = static_cast<int>(g_rooted.size()) - 1;
        std::vector<int> cur;
        std::vector<std::vector<int>> tuples;
        gen_canonical_child_tuples(sz - 1, max_prev_id, cur, tuples);
        for (const auto& tup : tuples) {
            RootedTree rt;
            rt.size = sz;
            rt.children = tup;
            int offset = 1;
            for (int cid : tup) {
                const auto& sub = g_rooted[cid];
                rt.edges.push_back({0, offset});
                for (auto [u, v] : sub.edges) {
                    rt.edges.push_back({u + offset, v + offset});
                }
                offset += sub.size;
            }
            int new_id = static_cast<int>(g_rooted.size());
            g_rooted.push_back(std::move(rt));
            g_by_size[sz].push_back(new_id);
        }
    }
}

struct FreeTree {
    int n;
    std::vector<std::pair<int, int>> edges;
};

static std::vector<FreeTree> generate_free_trees(int n) {
    std::vector<FreeTree> res;
    if (n == 1) {
        res.push_back({1, {}});
        return res;
    }
    int max_unicentroid_sub = (n - 1) / 2;
    int max_allowed_id = -1;
    for (int id = 0; id < static_cast<int>(g_rooted.size()); ++id) {
        if (g_rooted[id].size <= max_unicentroid_sub) {
            max_allowed_id = id;
        }
    }
    if (max_allowed_id >= 0) {
        std::vector<int> cur;
        std::vector<std::vector<int>> tuples;
        gen_canonical_child_tuples(n - 1, max_allowed_id, cur, tuples);
        for (const auto& tup : tuples) {
            FreeTree ft;
            ft.n = n;
            int offset = 1;
            for (int cid : tup) {
                const auto& sub = g_rooted[cid];
                ft.edges.push_back({0, offset});
                for (auto [u, v] : sub.edges) {
                    ft.edges.push_back({u + offset, v + offset});
                }
                offset += sub.size;
            }
            res.push_back(std::move(ft));
        }
    }
    if (n % 2 == 0) {
        int half = n / 2;
        const auto& half_ids = g_by_size[half];
        for (size_t i = 0; i < half_ids.size(); ++i) {
            for (size_t j = i; j < half_ids.size(); ++j) {
                const auto& t1 = g_rooted[half_ids[i]];
                const auto& t2 = g_rooted[half_ids[j]];
                FreeTree ft;
                ft.n = n;
                ft.edges.push_back({0, half});
                for (auto [u, v] : t1.edges) {
                    ft.edges.push_back({u, v});
                }
                for (auto [u, v] : t2.edges) {
                    ft.edges.push_back({u + half, v + half});
                }
                res.push_back(std::move(ft));
            }
        }
    }
    return res;
}

static std::string to_graph6(int n, const std::vector<std::pair<int, int>>& edges) {
    std::array<std::array<int, 32>, 32> adj{};
    for (auto [u, v] : edges) {
        adj[u][v] = adj[v][u] = 1;
    }
    std::string out;
    out.push_back(static_cast<char>(63 + n));
    int bit_buf = 0;
    int bit_cnt = 0;
    for (int j = 1; j < n; ++j) {
        for (int i = 0; i < j; ++i) {
            bit_buf = (bit_buf << 1) | adj[i][j];
            bit_cnt++;
            if (bit_cnt == 6) {
                out.push_back(static_cast<char>(63 + bit_buf));
                bit_buf = 0;
                bit_cnt = 0;
            }
        }
    }
    if (bit_cnt > 0) {
        bit_buf <<= (6 - bit_cnt);
        out.push_back(static_cast<char>(63 + bit_buf));
    }
    return out;
}

static void symmetric_eigenvalues_ld(int n, long double a[20][20], long double d[20]) {
    long double e[20] = {0.0L};
    for (int i = n - 1; i > 0; --i) {
        int l = i - 1;
        long double h = 0.0L;
        long double scale = 0.0L;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) {
                scale += std::fabs(a[i][k]);
            }
            if (scale == 0.0L) {
                e[i] = a[i][l];
            } else {
                for (int k = 0; k <= l; ++k) {
                    a[i][k] /= scale;
                    h += a[i][k] * a[i][k];
                }
                long double f = a[i][l];
                long double g = (f >= 0.0L ? -std::sqrt(h) : std::sqrt(h));
                e[i] = scale * g;
                h -= f * g;
                a[i][l] = f - g;
                f = 0.0L;
                for (int j = 0; j <= l; ++j) {
                    g = 0.0L;
                    for (int k = 0; k <= j; ++k) g += a[j][k] * a[i][k];
                    for (int k = j + 1; k <= l; ++k) g += a[k][j] * a[i][k];
                    e[j] = g / h;
                    f += e[j] * a[i][j];
                }
                long double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = a[i][j];
                    e[j] = g = e[j] - hh * f;
                    for (int k = 0; k <= j; ++k) {
                        a[j][k] -= (f * e[k] + g * a[i][k]);
                    }
                }
            }
        } else {
            e[i] = a[i][l];
        }
        d[i] = h;
    }
    e[0] = 0.0L;
    for (int i = 0; i < n; ++i) {
        d[i] = a[i][i];
    }
    for (int i = 1; i < n; ++i) {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0L;

    for (int l = 0; l < n; ++l) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < n - 1; ++m) {
                long double dd = std::fabs(d[m]) + std::fabs(d[m + 1]);
                if (std::fabs(e[m]) + dd == dd) break;
            }
            if (m != l) {
                if (++iter > 120) break;
                long double g = (d[l + 1] - d[l]) / (2.0L * e[l]);
                long double r = std::hypot(g, 1.0L);
                g = d[m] - d[l] + e[l] / (g + (g >= 0.0L ? std::fabs(r) : -std::fabs(r)));
                long double s = 1.0L, c = 1.0L, p = 0.0L;
                int i;
                for (i = m - 1; i >= l; --i) {
                    long double f = s * e[i];
                    long double b = c * e[i];
                    e[i + 1] = (r = std::hypot(f, g));
                    if (r == 0.0L) {
                        d[i + 1] -= p;
                        e[m] = 0.0L;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0L * c * b;
                    d[i + 1] = g + (p = s * r);
                    g = c * r - b;
                }
                if (r == 0.0L && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0L;
            }
        } while (m != l);
    }
    std::sort(d, d + n);
}

struct BoundaryChord {
    int n;
    int tidx;
    std::string g6;
    int u;
    int v;
    long double d_lam2;
    int64_t dk_num;
    int64_t dk_den;
};

struct DbFreeTreeInfo {
    int n;
    int tidx;
    std::string g6;
    long double lam2;
    int kb_chords;
    long double min_dlam2_on_kb;
    std::vector<int> deg_sorted;
};

struct NStats {
    int n = 0;
    int64_t trees_total = 0;
    int64_t sb = 0;
    int64_t kb = 0;
    int64_t db = 0;
    int64_t db_free = 0;
    int64_t ko = 0;
    int64_t so = 0;
    int64_t chords_total = 0;
    int64_t e_db = 0;
    int64_t e_ko = 0;
    int64_t e_so = 0;
    int64_t e_ww = 0;
    long double max_k_err = 0.0L;
    long double min_nonzero_abs_dlam2 = 1.0L;
    double elapsed_s = 0.0;
};

int main(int argc, char** argv) {
    int n_max = 16;
    if (argc >= 2) {
        n_max = std::stoi(argv[1]);
    }
    constexpr long double TOL_SPEC = 1e-13L;
    constexpr long double BOUNDARY_HI = 1e-6L;
    constexpr long double ZERO_NOISE = 1e-16L;

    build_rooted_up_to(n_max / 2 + 1);

    const std::array<int64_t, 17> A000055 = {
        0, 1, 1, 1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301, 3159, 7741, 19320
    };

    std::vector<NStats> all_stats;
    std::vector<BoundaryChord> all_boundaries;
    std::vector<DbFreeTreeInfo> all_dbfree;

    auto t_global0 = std::chrono::steady_clock::now();

    for (int n = 4; n <= n_max; ++n) {
        auto tn0 = std::chrono::steady_clock::now();
        auto trees = generate_free_trees(n);
        if (static_cast<int64_t>(trees.size()) != A000055[n]) {
            std::cerr << "FATAL A000055 mismatch at n=" << n << ": got " << trees.size()
                      << " expected " << A000055[n] << "\n";
            return 2;
        }

        NStats st;
        st.n = n;
        st.trees_total = static_cast<int64_t>(trees.size());

        int64_t sb = 0, kb = 0, db = 0, db_free = 0, ko = 0, so = 0;
        int64_t chords_tot = 0, e_db = 0, e_ko = 0, e_so = 0, e_ww = 0;
        long double max_k_err = 0.0L;
        long double min_nz = 1.0L;

        std::vector<BoundaryChord> n_bounds;
        std::vector<DbFreeTreeInfo> n_dbfree;

        #pragma omp parallel
        {
            long double local_max_err = 0.0L;
            long double local_min_nz = 1.0L;
            std::vector<BoundaryChord> local_bounds;
            std::vector<DbFreeTreeInfo> local_dbfree;

            #pragma omp for schedule(dynamic, 16) reduction(+:sb,kb,db,db_free,ko,so,chords_tot,e_db,e_ko,e_so,e_ww)
            for (int tidx = 0; tidx < static_cast<int>(trees.size()); ++tidx) {
                const auto& ft = trees[tidx];
                int adj_mat[20][20] = {};
                int deg[20] = {};
                std::vector<int> adj_list[20];
                for (auto [u, v] : ft.edges) {
                    adj_mat[u][v] = adj_mat[v][u] = 1;
                    deg[u]++;
                    deg[v]++;
                    adj_list[u].push_back(v);
                    adj_list[v].push_back(u);
                }

                int dist[20][20] = {};
                int parent_from[20][20] = {};
                int sub_deg_sum[20][20] = {};
                for (int s = 0; s < n; ++s) {
                    int order[20];
                    int head = 0, tail = 0;
                    order[tail++] = s;
                    parent_from[s][s] = -1;
                    dist[s][s] = 0;
                    while (head < tail) {
                        int x = order[head++];
                        for (int y : adj_list[x]) {
                            if (y != parent_from[s][x]) {
                                parent_from[s][y] = x;
                                dist[s][y] = dist[s][x] + 1;
                                order[tail++] = y;
                            }
                        }
                    }
                    for (int idx = n - 1; idx >= 0; --idx) {
                        int x = order[idx];
                        int sum_d = deg[x];
                        for (int y : adj_list[x]) {
                            if (y != parent_from[s][x]) {
                                sum_d += sub_deg_sum[s][y];
                            }
                        }
                        sub_deg_sum[s][x] = sum_d;
                    }
                }

                int64_t S0 = 0;
                int64_t row_wd[20] = {};
                for (int u = 0; u < n; ++u) {
                    for (int v = 0; v < n; ++v) {
                        row_wd[u] += static_cast<int64_t>(deg[v]) * dist[u][v];
                        if (u < v) {
                            S0 += static_cast<int64_t>(deg[u]) * deg[v] * dist[u][v];
                        }
                    }
                }
                int64_t D0 = 2 * (n - 1);

                long double inv_sqrt_d0[20];
                for (int u = 0; u < n; ++u) {
                    inv_sqrt_d0[u] = 1.0L / std::sqrt(static_cast<long double>(deg[u]));
                }
                long double L0[20][20] = {};
                for (int u = 0; u < n; ++u) {
                    L0[u][u] = 1.0L;
                    for (int v : adj_list[u]) {
                        L0[u][v] = -inv_sqrt_d0[u] * inv_sqrt_d0[v];
                    }
                }
                long double vals0[20] = {};
                symmetric_eigenvalues_ld(n, L0, vals0);
                long double lam2_0 = vals0[1];
                long double k0_spec = 0.0L;
                for (int i = 1; i < n; ++i) k0_spec += 1.0L / vals0[i];
                long double err0 = std::fabs(k0_spec - static_cast<long double>(S0) / static_cast<long double>(D0));
                if (err0 > local_max_err) local_max_err = err0;

                bool has_sb = false, has_kb = false, has_db = false, has_ko = false, has_so = false;
                int tree_kb_chords = 0;
                long double min_dlam2_on_kb = 10.0L;

                for (int a = 0; a < n; ++a) {
                    for (int b = a + 1; b < n; ++b) {
                        if (adj_mat[a][b]) continue;
                        chords_tot++;

                        int k_len = dist[a][b];
                        int64_t L_cyc = k_len + 1;
                        int path_v[20];
                        int cur = b;
                        for (int step = k_len; step >= 0; --step) {
                            path_v[step] = cur;
                            cur = parent_from[a][cur];
                        }
                        int64_t M1 = 0;
                        int64_t M2 = 0;
                        for (int i = 0; i <= k_len; ++i) {
                            int64_t sub_cur = sub_deg_sum[a][path_v[i]];
                            int64_t sub_nxt = (i < k_len ? sub_deg_sum[a][path_v[i + 1]] : 0);
                            int64_t W_i = sub_cur - sub_nxt;
                            if (i == 0) W_i += 1;
                            if (i == k_len) W_i += 1;
                            M1 += static_cast<int64_t>(i) * W_i;
                            M2 += static_cast<int64_t>(i) * static_cast<int64_t>(i) * W_i;
                        }
                        int64_t C_sum = static_cast<int64_t>(2 * n) * M2 - M1 * M1;
                        int64_t S1 = S0 + row_wd[a] + row_wd[b] + k_len;
                        int64_t K1_num = S1 * L_cyc - C_sum;
                        int64_t K1_den = static_cast<int64_t>(2 * n) * L_cyc;

                        int64_t dk_num = K1_num * D0 - S0 * K1_den;
                        int64_t dk_den = K1_den * D0;
                        bool kem_bad = (dk_num > 0);

                        long double inv_s1[20];
                        for (int u = 0; u < n; ++u) inv_s1[u] = inv_sqrt_d0[u];
                        inv_s1[a] = 1.0L / std::sqrt(static_cast<long double>(deg[a] + 1));
                        inv_s1[b] = 1.0L / std::sqrt(static_cast<long double>(deg[b] + 1));

                        long double L1[20][20] = {};
                        for (int u = 0; u < n; ++u) {
                            L1[u][u] = 1.0L;
                            for (int v : adj_list[u]) {
                                L1[u][v] = -inv_s1[u] * inv_s1[v];
                            }
                        }
                        L1[a][b] = L1[b][a] = -inv_s1[a] * inv_s1[b];

                        long double vals1[20] = {};
                        symmetric_eigenvalues_ld(n, L1, vals1);
                        long double lam2_1 = vals1[1];
                        long double k1_spec = 0.0L;
                        for (int i = 1; i < n; ++i) k1_spec += 1.0L / vals1[i];
                        long double err1 = std::fabs(k1_spec - static_cast<long double>(K1_num) / static_cast<long double>(K1_den));
                        if (err1 > local_max_err) local_max_err = err1;

                        long double d_lam2 = lam2_1 - lam2_0;
                        long double abs_dl = std::fabs(d_lam2);
                        if (abs_dl > ZERO_NOISE && abs_dl < local_min_nz) {
                            local_min_nz = abs_dl;
                        }
                        if (abs_dl > ZERO_NOISE && abs_dl < BOUNDARY_HI) {
                            local_bounds.push_back({n, tidx, to_graph6(n, ft.edges), a, b, d_lam2, dk_num, dk_den});
                        }

                        bool spec_bad = (d_lam2 < -TOL_SPEC);
                        if (spec_bad) has_sb = true;
                        if (kem_bad) {
                            has_kb = true;
                            tree_kb_chords++;
                            if (d_lam2 < min_dlam2_on_kb) min_dlam2_on_kb = d_lam2;
                        }
                        if (spec_bad && kem_bad) {
                            has_db = true;
                            e_db++;
                        } else if (spec_bad) {
                            has_so = true;
                            e_so++;
                        } else if (kem_bad) {
                            has_ko = true;
                            e_ko++;
                        } else {
                            e_ww++;
                        }
                    }
                }

                if (has_sb) sb++;
                if (has_kb) kb++;
                if (has_db) {
                    db++;
                } else {
                    db_free++;
                    std::vector<int> ds(deg, deg + n);
                    std::sort(ds.begin(), ds.end());
                    local_dbfree.push_back({
                        n, tidx, to_graph6(n, ft.edges), lam2_0, tree_kb_chords, min_dlam2_on_kb, std::move(ds)
                    });
                }
                if (has_ko) ko++;
                if (has_so) so++;
            }

            #pragma omp critical
            {
                if (local_max_err > max_k_err) max_k_err = local_max_err;
                if (local_min_nz < min_nz) min_nz = local_min_nz;
                for (auto& bc : local_bounds) n_bounds.push_back(std::move(bc));
                for (auto& df : local_dbfree) n_dbfree.push_back(std::move(df));
            }
        }

        std::sort(n_dbfree.begin(), n_dbfree.end(), [](const auto& x, const auto& y) { return x.tidx < y.tidx; });
        std::sort(n_bounds.begin(), n_bounds.end(), [](const auto& x, const auto& y) {
            return std::tie(x.tidx, x.u, x.v) < std::tie(y.tidx, y.u, y.v);
        });

        st.sb = sb;
        st.kb = kb;
        st.db = db;
        st.db_free = db_free;
        st.ko = ko;
        st.so = so;
        st.chords_total = chords_tot;
        st.e_db = e_db;
        st.e_ko = e_ko;
        st.e_so = e_so;
        st.e_ww = e_ww;
        st.max_k_err = max_k_err;
        st.min_nonzero_abs_dlam2 = min_nz;
        st.elapsed_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - tn0).count();

        all_stats.push_back(st);
        for (auto& bc : n_bounds) all_boundaries.push_back(std::move(bc));
        for (auto& df : n_dbfree) all_dbfree.push_back(std::move(df));

        std::cerr << "n=" << n << " trees=" << st.trees_total << " DB=" << st.db
                  << " DB_free=" << st.db_free << " KO=" << st.ko << " E_DB=" << st.e_db
                  << " maxKerr=" << std::scientific << std::setprecision(2) << st.max_k_err
                  << " min|dlam2|=" << st.min_nonzero_abs_dlam2
                  << " time=" << std::fixed << std::setprecision(2) << st.elapsed_s << "s\n";
    }

    double total_elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_global0).count();

    std::cout << "{\n";
    std::cout << "  \"n_max\": " << n_max << ",\n";
    std::cout << "  \"total_elapsed_s\": " << std::fixed << std::setprecision(3) << total_elapsed << ",\n";
    std::cout << "  \"per_n\": [\n";
    for (size_t i = 0; i < all_stats.size(); ++i) {
        const auto& s = all_stats[i];
        std::cout << "    {\"n\": " << s.n
                  << ", \"trees\": " << s.trees_total
                  << ", \"sb\": " << s.sb
                  << ", \"kb\": " << s.kb
                  << ", \"db\": " << s.db
                  << ", \"db_free\": " << s.db_free
                  << ", \"ko\": " << s.ko
                  << ", \"so\": " << s.so
                  << ", \"chords\": " << s.chords_total
                  << ", \"e_db\": " << s.e_db
                  << ", \"e_ko\": " << s.e_ko
                  << ", \"e_so\": " << s.e_so
                  << ", \"e_ww\": " << s.e_ww
                  << ", \"max_k_err\": " << std::scientific << std::setprecision(4) << s.max_k_err
                  << ", \"min_nonzero_dlam2\": " << s.min_nonzero_abs_dlam2
                  << ", \"elapsed_s\": " << std::fixed << std::setprecision(3) << s.elapsed_s
                  << "}" << (i + 1 < all_stats.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";
    std::cout << "  \"boundary_chords\": [\n";
    for (size_t i = 0; i < all_boundaries.size(); ++i) {
        const auto& b = all_boundaries[i];
        std::cout << "    {\"n\": " << b.n << ", \"tidx\": " << b.tidx
                  << ", \"g6\": \"" << b.g6 << "\", \"u\": " << b.u << ", \"v\": " << b.v
                  << ", \"d_lam2\": " << std::scientific << std::setprecision(12) << b.d_lam2
                  << ", \"dk_num\": " << b.dk_num << ", \"dk_den\": " << b.dk_den << "}"
                  << (i + 1 < all_boundaries.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";
    std::cout << "  \"db_free_trees\": [\n";
    for (size_t i = 0; i < all_dbfree.size(); ++i) {
        const auto& d = all_dbfree[i];
        std::cout << "    {\"n\": " << d.n << ", \"tidx\": " << d.tidx
                  << ", \"g6\": \"" << d.g6 << "\", \"lam2\": " << std::fixed << std::setprecision(15) << d.lam2
                  << ", \"kb_chords\": " << d.kb_chords
                  << ", \"min_dlam2_on_kb\": " << std::scientific << std::setprecision(4) << d.min_dlam2_on_kb
                  << ", \"deg\": [";
        for (size_t k = 0; k < d.deg_sorted.size(); ++k) {
            std::cout << d.deg_sorted[k] << (k + 1 < d.deg_sorted.size() ? "," : "");
        }
        std::cout << "]}" << (i + 1 < all_dbfree.size() ? "," : "") << "\n";
    }
    std::cout << "  ]\n}\n";
    return 0;
}
