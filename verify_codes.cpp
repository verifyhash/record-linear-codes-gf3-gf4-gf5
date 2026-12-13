// Standalone C++20 Exhaustive Verifier for Release 138 (GF(3), GF(4), GF(5))
// Build: g++ -O3 -std=c++20 -fopenmp verify_codes.cpp -o verify_codes
// Run:   ./verify_codes
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

static const uint8_t M4[4][4] = {{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};

bool verify_file(const std::string& path) {
    std::ifstream fin(path);
    if (!fin) { std::cerr << "Cannot open " << path << "\n"; return false; }
    int q = 0, n = 0, k = 0, d_exp = 0;
    uint64_t Ad_exp = 0;
    std::vector<std::vector<uint8_t>> G;
    std::string line;
    while (std::getline(fin, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (line.find('=') != std::string::npos && q == 0) {
            std::istringstream iss(line);
            std::string tok;
            while (iss >> tok) {
                auto eq = tok.find('=');
                auto key = tok.substr(0, eq);
                auto val = tok.substr(eq + 1);
                if (key == "q") q = std::stoi(val);
                else if (key == "n") n = std::stoi(val);
                else if (key == "k") k = std::stoi(val);
                else if (key == "d") d_exp = std::stoi(val);
                else if (key == "A_d") Ad_exp = std::stoull(val);
            }
        } else {
            std::vector<uint8_t> row;
            for (char ch : line) if (ch >= '0' && ch <= '9') row.push_back((uint8_t)(ch - '0'));
            if (!row.empty()) G.push_back(row);
        }
    }
    if ((int)G.size() != k || (int)G[0].size() != n) { std::cerr << "Dim mismatch\n"; return false; }

    uint8_t Gsc[20][8][256];
    for (int r = 0; r < k; ++r)
        for (int s = 0; s < q; ++s)
            for (int c = 0; c < n; ++c)
                Gsc[r][s][c] = (q == 4) ? M4[s][G[r][c]] : (uint8_t)((s * G[r][c]) % q);

    auto add_row = [&](uint8_t* dst, const uint8_t* src, const uint8_t* row) {
        if (q == 4) { for (int c = 0; c < n; ++c) dst[c] = src[c] ^ row[c]; }
        else { for (int c = 0; c < n; ++c) { int v = src[c] + row[c]; dst[c] = (uint8_t)(v >= q ? v - q : v); } }
    };

    struct Task { int pos; std::array<uint8_t, 256> cw; };
    std::vector<Task> tasks;
    for (int lead = 0; lead < k; ++lead) {
        std::array<uint8_t, 256> b{};
        for (int c = 0; c < n; ++c) b[c] = G[lead][c];
        if (k - 1 - lead <= 2) tasks.push_back({lead + 1, b});
        else {
            for (int s1 = 0; s1 < q; ++s1) {
                auto b1 = b;
                if (s1) add_row(b1.data(), b.data(), Gsc[lead + 1][s1]);
                for (int s2 = 0; s2 < q; ++s2) {
                    auto b2 = b1;
                    if (s2) add_row(b2.data(), b1.data(), Gsc[lead + 2][s2]);
                    tasks.push_back({lead + 3, b2});
                }
            }
        }
    }

    std::vector<uint64_t> hist(n + 1, 0);
    auto rec = [&](auto&& self, int pos, uint8_t* cw, uint64_t* h) -> void {
        if (pos == k) {
            int w = 0;
            for (int c = 0; c < n; ++c) w += (cw[c] != 0);
            h[w]++;
            return;
        }
        self(self, pos + 1, cw, h);
        uint8_t tmp[256];
        for (int s = 1; s < q; ++s) {
            add_row(tmp, cw, Gsc[pos][s]);
            self(self, pos + 1, tmp, h);
        }
    };

    #pragma omp parallel
    {
        std::vector<uint64_t> lh(n + 1, 0);
        #pragma omp for schedule(dynamic)
        for (size_t ti = 0; ti < tasks.size(); ++ti) {
            uint8_t cw[256];
            for (int c = 0; c < n; ++c) cw[c] = tasks[ti].cw[c];
            rec(rec, tasks[ti].pos, cw, lh.data());
        }
        #pragma omp critical
        for (int w = 0; w <= n; ++w) hist[w] += lh[w];
    }

    int d_got = 0;
    uint64_t tot = 0;
    for (int w = 0; w <= n; ++w) {
        tot += hist[w] * (uint64_t)(q - 1);
        if (d_got == 0 && w > 0 && hist[w] > 0) d_got = w;
    }
    uint64_t Ad_got = hist[d_got] * (uint64_t)(q - 1);
    bool ok = (hist[0] == 0 && d_got == d_exp && Ad_got == Ad_exp);
    std::cout << (ok ? "[VERIFY PASS] " : "[FAIL] ") << path << " : GF(" << q << ") ["
              << n << "," << k << "," << d_got << "] A_d=" << Ad_got
              << " total_nz=" << tot << "\n";
    return ok;
}

int main() {
    std::vector<std::string> files = {
        "codes/gf3_n230_k10_d142.txt",
        "codes/gf4_n222_k12_d144.txt",
        "codes/gf4_n217_k12_d140.txt",
        "codes/gf5_n91_k8_d63.txt",
    };
    bool all_ok = true;
    for (const auto& f : files) all_ok &= verify_file(f);
    return all_ok ? 0 : 1;
}
