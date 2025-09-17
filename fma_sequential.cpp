#include <bits/stdc++.h>
using namespace std;

// ---------------------- Utility types ----------------------
struct Point {
    double x, y;
};

double sqr(double x){ return x*x; }
double dist(const Point &a, const Point &b){ return sqrt(sqr(a.x - b.x) + sqr(a.y - b.y)); }

// Linear regression to compute slope of y vs x arrays (must be same length >= 2)
double linear_slope(const vector<double>& xs, const vector<double>& ys) {
    int n = xs.size();
    if (n < 2) return 0.0;
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int i = 0; i < n; ++i) {
        sx += xs[i];
        sy += ys[i];
        sxx += xs[i]*xs[i];
        sxy += xs[i]*ys[i];
    }
    double denom = n * sxx - sx * sx;
    if (fabs(denom) < 1e-15) return 0.0;
    double slope = (n * sxy - sx * sy) / denom;
    return slope;
}

// Compute M(p, tau) = (1/N) * sum_i s_i(p)^{-tau}
// s_list is vector of radius arrays: s_list[i][j] = radius for point i and the j-th p in pList
double compute_M_for_tau(const vector<double>& s_values_for_all_points, double tau) {
    // s_values_for_all_points length = N, contains s_i for a fixed p.
    int N = s_values_for_all_points.size();
    double sum = 0.0;
    for (int i = 0; i < N; ++i) {
        double s = s_values_for_all_points[i];
        // avoid s <= 0
        if (s <= 0) continue;
        sum += pow(s, -tau);
    }
    return sum / double(N);
}

// For a fixed tau, compute vector of log M for each p in pList
vector<double> compute_logM_for_tau(const vector<vector<double>>& s_for_each_p, double tau) {
    // s_for_each_p[k] is vector of s_i for all points at pList[k]
    int K = s_for_each_p.size();
    vector<double> logM(K);
    for (int k = 0; k < K; ++k) {
        double M = compute_M_for_tau(s_for_each_p[k], tau);
        if (M <= 0) logM[k] = -1e300; // handle possible 0
        else logM[k] = log(M);
    }
    return logM;
}

// For a given q, find tau_q such that slope(log M vs log p) == (1 - q)
// We use binary search on tau in [tau_min, tau_max]
double find_tau_for_q(const vector<vector<double>>& s_for_each_p,
                      const vector<int>& pList,
                      double q,
                      double tau_min = -50.0,
                      double tau_max = 50.0,
                      int max_iters = 60,
                      double tol = 1e-6) {
    int K = pList.size();
    vector<double> logp(K);
    for (int k = 0; k < K; ++k) logp[k] = log((double)pList[k]);

    auto slope_for_tau = [&](double tau)->double{
        vector<double> logM = compute_logM_for_tau(s_for_each_p, tau);
        // if any logM is -inf, slope calculation may be unstable; handle by filtering
        vector<double> xs, ys;
        for (int k = 0; k < K; ++k) {
            if (logM[k] < -1e200) continue;
            xs.push_back(logp[k]);
            ys.push_back(logM[k]);
        }
        if (xs.size() < 2) return 0.0;
        return linear_slope(xs, ys);
    };

    double target = 1.0 - q; // slope target
    double lo = tau_min, hi = tau_max;
    double slo = slope_for_tau(lo);
    double shi = slope_for_tau(hi);

    // If function is monotonic (usually slope decreases with tau), binary search works.
    // We will do a hybrid approach: check if target lies between slo and shi; if not, expand range.
    for (int expand = 0; expand < 4; ++expand) {
        if ((target >= min(slo, shi) && target <= max(slo, shi))) break;
        // expand range
        lo *= 2;
        hi *= 2;
        slo = slope_for_tau(lo);
        shi = slope_for_tau(hi);
    }

    // Binary search
    double mid = 0;
    for (int iter = 0; iter < max_iters; ++iter) {
        mid = 0.5 * (lo + hi);
        double smid = slope_for_tau(mid);
        // difference
        double diff = smid - target;
        if (fabs(diff) < tol) return mid;
        // decide which side to move: we need to know monotonic direction
        // Estimate sign by comparing slo and shi
        if (slo < shi) {
            // slope increases with tau
            if (smid < target) lo = mid, slo = smid;
            else hi = mid, shi = smid;
        } else {
            // slope decreases with tau
            if (smid > target) lo = mid, slo = smid;
            else hi = mid, shi = smid;
        }
    }
    return mid; // best estimate
}

// ---------------------- Main algorithm ----------------------
// Given points, pList (mass values), qList (moments), compute tau_q and D_q
struct FMAResult {
    vector<double> taus;
    vector<double> Dq;
    vector<double> qList;
};

FMAResult run_fma_sequential(const vector<Point>& pts, const vector<int>& pList, const vector<double>& qList) {
    int N = pts.size();
    int K = pList.size();
    // Precompute sorted distances for each point (excluding self)
    vector<vector<double>> sorted_dist(N);
    for (int i = 0; i < N; ++i) {
        sorted_dist[i].reserve(N-1);
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            sorted_dist[i].push_back(dist(pts[i], pts[j]));
        }
        sort(sorted_dist[i].begin(), sorted_dist[i].end());
    }

    // For each p in pList, construct s_for_each_p[k] : vector of s_i over points (radius to p-th neighbor)
    vector<vector<double>> s_for_each_p(K, vector<double>(N));
    for (int k = 0; k < K; ++k) {
        int p = pList[k];
        if (p < 1) p = 1;
        int idx = p-1; // 0-based index into sorted_dist
        for (int i = 0; i < N; ++i) {
            // if idx >= sorted_dist[i].size(), take largest distance
            if (idx >= (int)sorted_dist[i].size()) {
                s_for_each_p[k][i] = sorted_dist[i].back();
            } else {
                s_for_each_p[k][i] = sorted_dist[i][idx];
            }
            // avoid zero by enforcing a small floor
            if (s_for_each_p[k][i] <= 0) s_for_each_p[k][i] = 1e-12;
        }
    }

    // For each q, find tau and Dq
    int Q = qList.size();
    vector<double> taus(Q);
    vector<double> Dq(Q);
    for (int qi = 0; qi < Q; ++qi) {
        double q = qList[qi];
        // Find tau_q by binary searching tau such that slope(log M vs log p) == (1 - q)
        double tau_q = find_tau_for_q(s_for_each_p, pList, q);
        taus[qi] = tau_q;
        if (fabs(q - 1.0) > 1e-12) Dq[qi] = tau_q / (q - 1.0);
        else Dq[qi] = NAN; // q==1 special case (information dimension) requires limit
        cout << "q=" << q << "  tau=" << tau_q << "  Dq=" << Dq[qi] << "\n";
    }

    return {taus, Dq, qList};
}

// ---------------------- Example main ----------------------
int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    // Example: generate N random points in unit square
    int N = 10000; // choose small for demo; real datasets can be larger (beware N^2 cost)
    vector<Point> pts; pts.reserve(N);
    std::mt19937_64 rng(1234567);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    for (int i = 0; i < N; ++i) {
        pts.push_back({U(rng), U(rng)});
    }

    // pList: masses (p values). choose K values - must be >= 2 for regression.
    vector<int> pList = {2, 4, 8, 16, 32, 64, 128, 256, 512, 1024}; // example; choose appropriate range for your data

    // qList: moments q to analyze
    vector<double> qList = {-5.0, -2.0, -1.0, 0.0, 1.0, 2.0, 5.0}; // q=1 special handling omitted

    cout << "Running sequential FMA (N=" << N << ", K=" << pList.size() << ")\n";

    FMAResult res = run_fma_sequential(pts, pList, qList);

    cout << "\nResults summary:\n";
    for (size_t i = 0; i < res.qList.size(); ++i) {
        cout << "q=" << res.qList[i] << "  tau=" << res.taus[i] << "  Dq=" << res.Dq[i] << "\n";
    }

    return 0;
}