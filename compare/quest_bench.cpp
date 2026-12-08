#include "quest.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

struct Gate {
    std::string name;
    std::vector<int> qubits;
    double param = 0;
};

static std::string trim(const std::string& s) {
    size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? "" : s.substr(a, b - a + 1);
}

static int parseCircuit(const char* path, std::vector<Gate>& gates) {
    std::ifstream in(path);
    if (!in) { std::fprintf(stderr, "cannot open %s\n", path); std::exit(2); }
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    int numQubits = 0;
    std::stringstream ss(text);
    std::string stmt;
    while (std::getline(ss, stmt, ';')) {
        stmt = trim(stmt);
        if (stmt.empty() || stmt.rfind("OPENQASM", 0) == 0 || stmt.rfind("include", 0) == 0 ||
            stmt.rfind("creg", 0) == 0 || stmt.rfind("measure", 0) == 0 || stmt.rfind("barrier", 0) == 0)
            continue;
        if (stmt.rfind("qreg", 0) == 0) {
            numQubits = std::atoi(stmt.substr(stmt.find('[') + 1).c_str());
            continue;
        }
        Gate g;
        size_t sp = stmt.find_first_of(" (");
        g.name = stmt.substr(0, sp);
        size_t rest = sp;
        if (stmt[sp] == '(') {
            size_t close = stmt.find(')', sp);
            std::string expr = stmt.substr(sp + 1, close - sp - 1);
            if (expr.find("pi") != std::string::npos) {
                std::fprintf(stderr, "symbolic angles are not supported: %s\n", stmt.c_str());
                std::exit(2);
            }
            g.param = std::strtod(expr.c_str(), nullptr);
            rest = close + 1;
        }
        std::string args = stmt.substr(rest);
        for (size_t p = args.find('['); p != std::string::npos; p = args.find('[', p + 1))
            g.qubits.push_back(std::atoi(args.c_str() + p + 1));
        gates.push_back(g);
    }
    return numQubits;
}

static void run(Qureg q, const std::vector<Gate>& gates, bool noisy, double p1, double gamma, double p2) {
    initZeroState(q);
    for (const Gate& g : gates) {
        const std::string& n = g.name;
        int a = g.qubits[0];
        if (n == "h") applyHadamard(q, a);
        else if (n == "x") applyPauliX(q, a);
        else if (n == "y") applyPauliY(q, a);
        else if (n == "z") applyPauliZ(q, a);
        else if (n == "s") applyS(q, a);
        else if (n == "t") applyT(q, a);
        else if (n == "rx") applyRotateX(q, a, g.param);
        else if (n == "ry") applyRotateY(q, a, g.param);
        else if (n == "rz") applyRotateZ(q, a, g.param);
        else if (n == "cx") applyControlledPauliX(q, a, g.qubits[1]);
        else if (n == "cz") applyControlledPauliZ(q, a, g.qubits[1]);
        else if (n == "swap") applySwap(q, a, g.qubits[1]);
        else { std::fprintf(stderr, "unsupported gate %s\n", n.c_str()); std::exit(2); }
        if (!noisy) continue;
        if (g.qubits.size() == 1) {
            if (p1 > 0) mixDepolarising(q, a, p1);
            if (gamma > 0) mixDamping(q, a, gamma);
        } else if (p2 > 0) {
            mixTwoQubitDepolarising(q, a, g.qubits[1], p2);
        }
    }
    (void) calcTotalProb(q);
}

int main(int argc, char** argv) {
    if (argc != 9) {
        std::fprintf(stderr, "usage: %s file.qasm sv|dm|dmfull cpu reps p1 gamma p2 state_out|-\n", argv[0]);
        return 2;
    }
    std::vector<Gate> gates;
    int n = parseCircuit(argv[1], gates);
    bool full = std::string(argv[2]) == "dmfull";
    bool dm = full || std::string(argv[2]) == "dm";
    int reps = std::atoi(argv[4]);
    double p1 = std::atof(argv[5]), gamma = std::atof(argv[6]), p2 = std::atof(argv[7]);

    initQuESTEnv();

    Qureg q = createCustomQureg(n, dm ? 1 : 0, 0, 0, getQuESTEnv().isMultithreaded);

    run(q, gates, dm, p1, gamma, p2);
    double best = 1e300;
    for (int r = 0; r < reps; r++) {
        auto t0 = std::chrono::steady_clock::now();
        run(q, gates, dm, p1, gamma, p2);
        double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (t < best) best = t;
    }
    std::printf("time %.9f\nqubits %d gates %zu\n", best, n, gates.size());

    if (std::string(argv[8]) != "-") {
        FILE* f = std::fopen(argv[8], "w");
        qindex dim = (qindex) 1 << n;
        for (qindex i = 0; i < dim; i++) {
            if (full) {
                for (qindex j = 0; j < dim; j++) {
                    qcomp a = getDensityQuregAmp(q, i, j);
                    std::fprintf(f, "%.17g %.17g\n", (double) std::real(a), (double) std::imag(a));
                }
            } else if (dm) {
                std::fprintf(f, "%.17g\n", (double) calcProbOfBasisState(q, i));
            } else {
                qcomp a = getQuregAmp(q, i);
                std::fprintf(f, "%.17g %.17g\n", (double) std::real(a), (double) std::imag(a));
            }
        }
        std::fclose(f);
    }
    destroyQureg(q);
    finalizeQuESTEnv();
    return 0;
}
