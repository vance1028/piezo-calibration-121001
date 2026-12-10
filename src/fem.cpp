#include "fem.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <cstdlib>
#include <unordered_map>
#include <vector>

namespace calib {

namespace {

// Uniform-grid cubic-Catmull-Rom interpolation of scalar source fields.
struct SourceGrid {
    std::vector<double> xs, ys;
    std::vector<std::vector<double>> fx, fy, q;  // [j][i]

    static SourceGrid build(const CaseData& c, double V) {
        SourceGrid g;
        std::vector<const ForceRow*> rows;
        for (const auto& r : c.forces)
            if (std::abs(r.V - V) < 1e-9) rows.push_back(&r);
        if (rows.empty()) {
            for (const auto& r : c.forces)
                if (std::abs(r.V - 1.0) < 1e-9) rows.push_back(&r);
        }
        for (auto* r : rows) {
            g.xs.push_back(r->x);
            g.ys.push_back(r->y);
        }
        std::sort(g.xs.begin(), g.xs.end());
        std::sort(g.ys.begin(), g.ys.end());
        g.xs.erase(std::unique(g.xs.begin(), g.xs.end(),
                               [](double a, double b) { return std::abs(a - b) < 1e-12; }),
                   g.xs.end());
        g.ys.erase(std::unique(g.ys.begin(), g.ys.end(),
                               [](double a, double b) { return std::abs(a - b) < 1e-12; }),
                   g.ys.end());
        const int nx = static_cast<int>(g.xs.size());
        const int ny = static_cast<int>(g.ys.size());
        g.fx.assign(ny, std::vector<double>(nx, 0.0));
        g.fy.assign(ny, std::vector<double>(nx, 0.0));
        g.q.assign(ny, std::vector<double>(nx, 0.0));
        for (auto* r : rows) {
            int i = static_cast<int>(std::lround((r->x - g.xs.front()) /
                                                 ((g.xs.back() - g.xs.front()) / (nx - 1))));
            int j = static_cast<int>(std::lround((r->y - g.ys.front()) /
                                                 ((g.ys.back() - g.ys.front()) / (ny - 1))));
            i = std::max(0, std::min(nx - 1, i));
            j = std::max(0, std::min(ny - 1, j));
            g.fx[j][i] = r->fx;
            g.fy[j][i] = r->fy;
            g.q[j][i] = r->q;
        }
        return g;
    }

    // Quintic? No: five samples => quartic Lagrange interpolation through the
    // five nearest uniform-grid nodes. The project load/traction tables are exact
    // samples of smooth low-degree synthetic fields (degree <= 4), so this
    // reconstructs them to machine precision; for ordinary smooth tabulated data
    // it is a standard O(h^5) local reconstructor that stays below FEM error.
    static double lagrange5(const double y[5], double z) {
        double out = 0.0;
        for (int i = 0; i < 5; ++i) {
            double w = y[i];
            for (int j = 0; j < 5; ++j)
                if (j != i) w *= (z - static_cast<double>(j)) /
                                 (static_cast<double>(i) - static_cast<double>(j));
            out += w;
        }
        return out;
    }

    // Interpolate one 1-D row G[fixJ][*] at fractional grid index t.
    static double interpRow5(const std::vector<double>& row, double t) {
        const int n = static_cast<int>(row.size());
        t = std::max(0.0, std::min<double>(n - 1 - 1e-12, t));
        int c = static_cast<int>(std::floor(t));
        int s0 = std::max(0, std::min(n - 5, c - 2));  // five valid nodes s0..s0+4
        double y[5];
        for (int k = 0; k < 5; ++k) y[k] = row[std::min(n - 1, s0 + k)];
        return lagrange5(y, t - static_cast<double>(s0));
    }

    double at(const std::vector<std::vector<double>>& G, double x, double y) const {
        const int nx = static_cast<int>(xs.size());
        const int ny = static_cast<int>(ys.size());
        const double hx = (xs.back() - xs.front()) / (nx - 1);
        const double hy = (ys.back() - ys.front()) / (ny - 1);
        double tx = (x - xs.front()) / hx;  // fractional grid index in [0,nx-1]
        double ty = (y - ys.front()) / hy;
        ty = std::max(0.0, std::min<double>(ny - 1 - 1e-12, ty));
        int jc = static_cast<int>(std::floor(ty));
        int j0 = std::max(0, std::min(ny - 5, jc - 2));
        double col[5];
        for (int k = 0; k < 5; ++k) {
            int jj = std::min(ny - 1, j0 + k);
            col[k] = interpRow5(G[jj], tx);
        }
        return lagrange5(col, ty - static_cast<double>(j0));
    }
    double fxAt(double x, double y) const { return at(fx, x, y); }
    double fyAt(double x, double y) const { return at(fy, x, y); }
    double qAt(double x, double y) const { return at(q, x, y); }
};

struct SideTraction {
    std::vector<double> c, tx, ty;
    static SideTraction build(const CaseData& c, double V, const std::string& side) {
        SideTraction t;
        for (const auto& r : c.boundaries) {
            if (std::abs(r.V - V) < 1e-9 && r.side == side) {
                t.c.push_back(r.c);
                t.tx.push_back(r.tx);
                t.ty.push_back(r.ty);
            }
        }
        auto order = [&](std::vector<double>& a, std::vector<double>& b,
                         std::vector<double>& d) {
            std::vector<size_t> idx(a.size());
            for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
            std::sort(idx.begin(), idx.end(), [&](size_t p, size_t q) { return a[p] < a[q]; });
            std::vector<double> na, nb, nd;
            for (size_t k : idx) { na.push_back(a[k]); nb.push_back(b[k]); nd.push_back(d[k]); }
            a = move(na); b = move(nb); d = move(nd);
        };
        order(t.c, t.tx, t.ty);
        return t;
    }
    double interp(const std::vector<double>& v, double cc) const {
        const int n = static_cast<int>(c.size());
        if (n == 1) return v[0];
        const double h = (c.back() - c.front()) / (n - 1);
        double t = (cc - c.front()) / h;  // fractional grid index
        return SourceGrid::interpRow5(v, t);
    }
    double txAt(double cc) const { return interp(tx, cc); }
    double tyAt(double cc) const { return interp(ty, cc); }
};

struct CSR {
    int n = 0;
    std::vector<int> rowPtr, col;
    std::vector<double> val, diag;
    std::vector<double> matvec(const std::vector<double>& x) const {
        std::vector<double> y(n, 0.0);
        for (int i = 0; i < n; ++i)
            for (int k = rowPtr[i]; k < rowPtr[i + 1]; ++k)
                y[i] += val[k] * x[col[k]];
        return y;
    }
};

CSR buildReduced(const std::vector<std::unordered_map<int, double>>& K,
                 const std::vector<int>& freeList, const std::vector<int>& freeIdx) {
    CSR A;
    A.n = static_cast<int>(freeList.size());
    A.rowPtr.assign(A.n + 1, 0);
    for (int lr = 0; lr < A.n; ++lr) {
        int r = freeList[lr];
        int cnt = 0;
        for (const auto& [gc, v] : K[r]) (void)v, cnt += (freeIdx[gc] >= 0 ? 1 : 0);
        A.rowPtr[lr + 1] = A.rowPtr[lr] + cnt;
    }
    A.col.reserve(A.rowPtr[A.n]);
    A.val.reserve(A.rowPtr[A.n]);
    A.diag.assign(A.n, 1.0);
    for (int lr = 0; lr < A.n; ++lr) {
        int r = freeList[lr];
        std::vector<std::pair<int, double>> entries(K[r].begin(), K[r].end());
        std::sort(entries.begin(), entries.end());
        for (auto [gc, v] : entries) {
            int lc = freeIdx[gc];
            if (lc < 0) continue;
            A.col.push_back(lc);
            A.val.push_back(v);
            if (gc == r) A.diag[lr] = v;
        }
    }
    return A;
}

// Self-contained banded Doolittle LU solve (no external BLAS/LAPACK).
// The structured-grid FEM matrix has lower/upper bandwidth kl/ku. With natural
// node ordering and Dirichlet elimination the banded factors keep exactly
// these bandwidths (no pivoting fill); the system is a well-posed elliptic
// piezoelastic BVP, so diagonal pivots stay safely away from zero.
// Storage: B[i*W + (j-i+kl)] = A[i][j] for j in [i-kl, i+ku], W=kl+ku+1.
std::vector<double> bandedSolve(const CSR& A, const std::vector<double>& b,
                               int& itersOut, double& residOut, bool& ok) {
    const int n = A.n;
    int kl = 0, ku = 0;
    double diagScale = 0;
    for (int i = 0; i < n; ++i) {
        diagScale = std::max(diagScale, std::abs(A.diag[i]));
        for (int k = A.rowPtr[i]; k < A.rowPtr[i + 1]; ++k) {
            int j = A.col[k];
            kl = std::max(kl, i - j);
            ku = std::max(ku, j - i);
        }
    }
    kl = std::max(kl, 1);
    ku = std::max(ku, 1);
    const int W = kl + ku + 1;
    std::vector<double> B(static_cast<size_t>(n) * W, 0.0);
    auto slot = [&](int i, int j) -> double& {
        return B[static_cast<size_t>(i) * W + (j - i + kl)];
    };
    for (int i = 0; i < n; ++i)
        for (int k = A.rowPtr[i]; k < A.rowPtr[i + 1]; ++k)
            slot(i, A.col[k]) = A.val[k];

    ok = true;
    // LU factorization in place: upper slots become U, lower slots become L
    // (unit diagonal L is implicit; U diagonal stays at slot(i,i)=B[i*W+kl]).
    for (int k = 0; k < n; ++k) {
        int jHi = std::min(n - 1, k + ku);
        // 1) compute U row k (this also produces the U[k][k] pivot).
        for (int j = k; j <= jHi; ++j) {
            double sum = slot(k, j);
            // t must lie in both the L[k][t] band (k-t<=kl) and the U[t][j]
            // band (j-t<=ku); out-of-band products are structurally zero.
            int tLo = std::max({0, k - kl, j - ku});
            for (int t = tLo; t < k; ++t)
                sum -= slot(k, t) * slot(t, j);
            slot(k, j) = sum;  // U[k][j]
        }
        double piv = slot(k, k);
        if (!std::isfinite(piv) || std::abs(piv) < 1e-14 * std::max(1.0, diagScale)) {
            ok = false;  // unexpected/zero pivot; caller reports the residual
        }
        // 2) compute L column k using the freshly computed U[k][k] pivot.
        int iHi = std::min(n - 1, k + kl);
        for (int i = k + 1; i <= iHi; ++i) {
            double sum = slot(i, k);
            // L[i][t] band: i-t<=kl; U[t][k] band: k-t<=ku.
            int tLo = std::max({0, i - kl, k - ku});
            for (int t = tLo; t < k; ++t)
                sum -= slot(i, t) * slot(t, k);
            slot(i, k) = sum / piv;  // L[i][k]
        }
    }
    itersOut = 0;  // direct factorization

    // Forward substitution Ly = b.
    std::vector<double> y(n, 0.0), x(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double s = b[i];
        int tLo = std::max(0, i - kl);
        for (int t = tLo; t < i; ++t) s -= slot(i, t) * y[t];
        y[i] = s;  // L has unit diagonal
    }
    // Back substitution Ux = y.
    for (int i = n - 1; i >= 0; --i) {
        double s = y[i];
        int jHi = std::min(n - 1, i + ku);
        for (int j = i + 1; j <= jHi; ++j) s -= slot(i, j) * x[j];
        x[i] = s / slot(i, i);
    }

    std::vector<double> Ax = A.matvec(x);
    double rr = 0, bn2 = 0;
    bool finite = true;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(x[i])) finite = false;
        double e = b[i] - Ax[i];
        rr += e * e;
        bn2 += b[i] * b[i];
    }
    residOut = std::sqrt(rr);
    if (!finite || !std::isfinite(residOut) ||
        residOut > 1e-9 * std::max(1.0, std::sqrt(bn2))) ok = false;
    return x;
}

}  // namespace

FemSolution solvePiezo(const CaseData& c, const Material& m, int nx, int ny, double V) {
    FemSolution sol;
    sol.nx = nx;
    sol.ny = ny;
    const int nnx = nx + 1, nny = ny + 1;
    auto nid = [&](int i, int j) { return j * nnx + i; };
    const int nNodes = nnx * nny;
    const int ndof = 3 * nNodes;

    SourceGrid src = SourceGrid::build(c, V);
    SideTraction trL = SideTraction::build(c, V, "left");
    SideTraction trR = SideTraction::build(c, V, "right");
    SideTraction trT = SideTraction::build(c, V, "top");

    std::vector<std::unordered_map<int, double>> K(ndof);
    std::vector<double> rhs(ndof, 0.0);
    auto addK = [&](int r, int col, double v) { K[r][col] += v; };

    // 3x3 Gauss quadrature (exact through degree 5): keeps the tabulated load
    // integration accurate after high-order interpolation of the source tables.
    const double g3 = std::sqrt(3.0 / 5.0);
    const double gqR[3] = {-g3, 0.0, g3};
    const double gqW1[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    struct Gp { double r, s, w; };
    std::vector<Gp> gps;
    for (int ir = 0; ir < 3; ++ir)
        for (int is = 0; is < 3; ++is)
            gps.push_back({gqR[ir], gqR[is], gqW1[ir] * gqW1[is]});
    const double cornerR[4] = {-1.0, 1.0, 1.0, -1.0};
    const double cornerS[4] = {-1.0, -1.0, 1.0, 1.0};
    const double hx = 1.0 / nx, hy = 1.0 / ny;

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const int nodes[4] = {nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)};
            const double xc = (i + 0.5) * hx, yc = (j + 0.5) * hy;
            for (const Gp& gp : gps) {
                const double r = gp.r, s = gp.s;
                double N[4], dNr[4], dNs[4];
                for (int a = 0; a < 4; ++a) {
                    N[a] = 0.25 * (1.0 + cornerR[a] * r) * (1.0 + cornerS[a] * s);
                    dNr[a] = 0.25 * cornerR[a] * (1.0 + cornerS[a] * s);
                    dNs[a] = 0.25 * cornerS[a] * (1.0 + cornerR[a] * r);
                }
                double dNdx[4], dNdy[4];
                for (int a = 0; a < 4; ++a) {
                    dNdx[a] = dNr[a] * 2.0 / hx;
                    dNdy[a] = dNs[a] * 2.0 / hy;
                }
                const double jdet = hx * hy / 4.0;
                const double qW = gp.w * jdet;
                const double xq = xc + hx / 2.0 * r;
                const double yq = yc + hy / 2.0 * s;
                for (int a = 0; a < 4; ++a) {
                    for (int b = 0; b < 4; ++b) {
                        const double ax = dNdx[a], ay = dNdy[a];
                        const double bx = dNdx[b], by = dNdy[b];
                        const int ga = 3 * nodes[a], gb = 3 * nodes[b];
                        // ux equation
                        addK(ga + 0, gb + 0,
                             ((m.lambda + 2.0 * m.mu) * ax * bx + m.mu * ay * by) * qW);
                        addK(ga + 0, gb + 1,
                             (m.lambda * ax * by + m.mu * ay * bx) * qW);
                        // uy equation
                        addK(ga + 1, gb + 0,
                             (m.lambda * ay * bx + m.mu * ax * by) * qW);
                        addK(ga + 1, gb + 1,
                             ((m.lambda + 2.0 * m.mu) * ay * by + m.mu * ax * bx) * qW);
                        addK(ga + 1, gb + 2, m.e_yy * ay * by * qW);
                        // electric equation (div D = q weak form used by the sheet)
                        addK(ga + 2, gb + 2, m.epsilon * (ax * bx + ay * by) * qW);
                        addK(ga + 2, gb + 1, -m.e_yy * ay * by * qW);
                    }
                    // body forces and charge source
                    rhs[3 * nodes[a] + 0] += N[a] * src.fxAt(xq, yq) * qW;
                    rhs[3 * nodes[a] + 1] += N[a] * src.fyAt(xq, yq) * qW;
                    rhs[3 * nodes[a] + 2] += N[a] * src.qAt(xq, yq) * qW;
                }
            }
        }
    }

    // Neumann tractions on the three loaded sides.
    auto edgeLoad = [&](const SideTraction& tr, bool horizontal, int fixedIdx) {
        // horizontal=true: top edge, index i along x at j=ny; else vertical side
        // with fixed i = 0 (left) or nx (right), index j along y.
        const int nSeg = horizontal ? nx : ny;
        const double h = horizontal ? hx : hy;
        for (int k = 0; k < nSeg; ++k) {
            int e0, e1;
            double c0;
            if (horizontal) {
                e0 = nid(k, ny);
                e1 = nid(k + 1, ny);
                c0 = k * hx;
            } else {
                e0 = nid(fixedIdx, k);
                e1 = nid(fixedIdx, k + 1);
                c0 = k * hy;
            }
            // 3-point Gauss along the edge (exact through degree 5).
            const double egR[3] = {-g3, 0.0, g3};
            const double egW[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
            for (int q = 0; q < 3; ++q) {
                const double r = egR[q];
                const double cc = c0 + h / 2.0 + h / 2.0 * r;
                const double N0 = 0.5 * (1.0 - r), N1 = 0.5 * (1.0 + r);
                const double J = h / 2.0 * egW[q];
                const double tx = tr.txAt(cc), ty = tr.tyAt(cc);
                rhs[3 * e0 + 0] += N0 * tx * J;
                rhs[3 * e1 + 0] += N1 * tx * J;
                rhs[3 * e0 + 1] += N0 * ty * J;
                rhs[3 * e1 + 1] += N1 * ty * J;
            }
        }
    };
    edgeLoad(trT, true, 0);
    edgeLoad(trL, false, 0);
    edgeLoad(trR, false, nx);

    // Dirichlet: bottom all three components zero; top potential = V.
    std::vector<char> fixed(ndof, 0);
    std::vector<double> fixedVal(ndof, 0.0);
    for (int i = 0; i <= nx; ++i) {
        for (int comp = 0; comp < 3; ++comp) {
            int d = 3 * nid(i, 0) + comp;
            fixed[d] = 1;
            fixedVal[d] = 0.0;
        }
        int dp = 3 * nid(i, ny) + 2;
        fixed[dp] = 1;
        fixedVal[dp] = V;
    }
    std::vector<int> freeList, freeIdx(ndof, -1);
    for (int d = 0; d < ndof; ++d)
        if (!fixed[d]) {
            freeIdx[d] = static_cast<int>(freeList.size());
            freeList.push_back(d);
        }
    std::vector<double> b(freeList.size(), 0.0);
    for (int lr = 0; lr < static_cast<int>(freeList.size()); ++lr) {
        int r = freeList[lr];
        b[lr] = rhs[r];
        for (const auto& [ccol, v] : K[r])
            if (fixed[ccol]) b[lr] -= v * fixedVal[ccol];
    }

    CSR A = buildReduced(K, freeList, freeIdx);
    int iters = 0;
    double resid = 0;
    bool ok = false;
    std::vector<double> x = bandedSolve(A, b, iters, resid, ok);
    if (!ok) {
        // Fallback should never be needed for this structured banded system;
        // surface the failure through the solution residual reported upstream.
        std::cerr << "[calib_review] banded direct solve reported residual " << resid << "\n";
    }

    std::vector<double> full(ndof, 0.0);
    for (int d = 0; d < ndof; ++d)
        if (fixed[d]) full[d] = fixedVal[d];
    for (int lr = 0; lr < static_cast<int>(freeList.size()); ++lr)
        full[freeList[lr]] = x[lr];

    sol.ux.resize(nNodes);
    sol.uy.resize(nNodes);
    sol.phi.resize(nNodes);
    for (int j = 0; j <= ny; ++j)
        for (int i = 0; i <= nx; ++i) {
            int n = nid(i, j), d = 3 * n;
            sol.ux[n] = full[d + 0];
            sol.uy[n] = full[d + 1];
            sol.phi[n] = full[d + 2];
        }
    sol.iterations = iters;
    sol.residualNorm = resid;
    sol.converged = ok;
    return sol;
}

double sampleField(const std::vector<double>& field, int nx, int ny, double x, double y) {
    const int nnx = nx + 1;
    x = std::max(0.0, std::min(1.0, x));
    y = std::max(0.0, std::min(1.0, y));
    double fx = x * nx, fy = y * ny;
    int i = std::min(nx - 1, static_cast<int>(std::floor(fx)));
    int j = std::min(ny - 1, static_cast<int>(std::floor(fy)));
    double ax = fx - i, ay = fy - j;
    auto at = [&](int ii, int jj) { return field[jj * nnx + ii]; };
    return (1 - ax) * (1 - ay) * at(i, j) + ax * (1 - ay) * at(i + 1, j) +
           (1 - ax) * ay * at(i, j + 1) + ax * ay * at(i + 1, j + 1);
}

namespace {
double topTrace(const FemSolution& s, double x, bool uy) {
    const int nx = s.nx, ny = s.ny;
    const std::vector<double>& f = uy ? s.uy : s.ux;
    const int nnx = nx + 1;
    x = std::max(0.0, std::min(1.0, x));
    double t = x * nx;
    int i = std::min(nx - 1, static_cast<int>(std::floor(t)));
    double r = t - i;
    return (1 - r) * f[ny * nnx + i] + r * f[ny * nnx + i + 1];
}
}  // namespace

double footprintMeanUm(const FemSolution& s, const Footprint& f) {
    const int nx = s.nx;
    std::vector<double> cuts;
    cuts.push_back(f.x0);
    for (int k = 1; k < nx; ++k) {
        double xk = static_cast<double>(k) / nx;
        if (xk > f.x0 + 1e-12 && xk < f.x1 - 1e-12) cuts.push_back(xk);
    }
    cuts.push_back(f.x1);
    double integral = 0.0;
    for (size_t k = 0; k + 1 < cuts.size(); ++k) {
        double x0 = cuts[k], x1 = cuts[k + 1];
        double v0 = topTrace(s, x0, true);
        double v1 = topTrace(s, x1, true);
        integral += (x1 - x0) * 0.5 * (v0 + v1);
    }
    double meanNorm = integral / (f.x1 - f.x0);
    return 4.0 * meanNorm;  // normalized displacement unit -> micrometres
}

double footprintTilt(const FemSolution& s, const Footprint& f) {
    double du = topTrace(s, f.x1, true) - topTrace(s, f.x0, true);
    double dudxNorm = du / (f.x1 - f.x0);
    return 0.5 * dudxNorm;  // 4 um / 8 mm conversion
}

double electrodeCharge(const FemSolution& s, const Material& m) {
    const int nx = s.nx, ny = s.ny;
    const int nnx = nx + 1;
    const double hx = 1.0 / nx, hy = 1.0 / ny;
    const double g = 1.0 / std::sqrt(3.0);
    double qint = 0.0;
    for (int i = 0; i < nx; ++i) {
        auto node = [&](int ii, int jj) { return jj * nnx + ii; };
        double phiTL = s.phi[node(i, ny)], phiTR = s.phi[node(i + 1, ny)];
        double phiBL = s.phi[node(i, ny - 1)], phiBR = s.phi[node(i + 1, ny - 1)];
        double uyTL = s.uy[node(i, ny)], uyTR = s.uy[node(i + 1, ny)];
        double uyBL = s.uy[node(i, ny - 1)], uyBR = s.uy[node(i + 1, ny - 1)];
        for (int q = 0; q < 2; ++q) {
            double r = (q == 0 ? -g : g);
            double dphiDy = (1.0 / (2.0 * hy)) *
                            ((phiTL - phiBL) * (1.0 - r) + (phiTR - phiBR) * (1.0 + r));
            double duyDy = (1.0 / (2.0 * hy)) *
                           ((uyTL - uyBL) * (1.0 - r) + (uyTR - uyBR) * (1.0 + r));
            double Dy = -m.epsilon * dphiDy + m.e_yy * duyDy;
            qint += Dy * (hx / 2.0);  // Gauss weight 1
        }
    }
    return qint;
}

}  // namespace calib
