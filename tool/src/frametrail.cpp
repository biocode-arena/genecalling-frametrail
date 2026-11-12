// FrameTrail - a self-training prokaryotic / phage gene finder.
// Everything is learned from the input sequence itself (see NOTES.md).
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>
using namespace std;

static int NT = 8;
static int VERBOSE = 0;

template <class F>
static void parfor(int n, F f) {
  int nt = min(NT, n);
  if (nt <= 1) {
    for (int i = 0; i < n; i++) f(i);
    return;
  }
  atomic<int> next(0);
  vector<thread> th;
  for (int t = 0; t < nt; t++)
    th.emplace_back([&] {
      for (;;) {
        int i = next.fetch_add(1);
        if (i >= n) break;
        f(i);
      }
    });
  for (auto& x : th) x.join();
}

// ---------------------------------------------------------------- data
struct Contig {
  string name;
  int n = 0;
  vector<uint8_t> s[2];   // 0: forward, 1: reverse complement; codes 0..3, 4 = N
  vector<uint16_t> H[2];  // hexamer ending at each base (4096 = invalid)
  double gc = 0.5;
  long acgt = 0;
};

enum { ATG = 14, GTG = 46, TTG = 62, TAA = 48, TAG = 50, TGA = 56 };
enum { ST_ATG = 0, ST_GTG = 1, ST_TTG = 2, ST_EDGE = 3 };
static const int RBSW = 6;   // motif width
static const int NSP = 12;   // spacer 3..14
static const int UPW = 0;    // reserved

struct Params {
  double T = 6.0;        // per-gene penalty (nats)
  int minLen = 90;       // minimum gene length incl. stop
  int minLenEdge = 90;   // minimum for genes cut by a contig end
  double ovPen = 0.10;   // per-base overlap penalty
  int ovSame = 60, ovConv = 150, ovDiv = 45;
  double A = 200.0;      // Markov interpolation strength
  int iters = 4;
  double rbsW = 1.0;
  double stW = 1.0;
  double lenBonus = 0.0;
  int useRbs = 1;
  int forceCode = -1;    // -1 auto, 0 std, 1 noTGA, 2 noTAG
  int forceMode = -1;    // -1 auto, 0 single, 1 mixed
  double codeMargin = 0.05;
  int emRounds = 2;
  double Tfinal = -1e9;
  double Tedge = 3.0;
  int K = 0;
  int mixedCode = 1;
  double opB = 2.0;
  int opGap = 60;
  double upBonus = 0.03;
  double upCap = 1.5;
  int nearK = 3;
  double Tsmall = 3.0;
  double Tbig = 6.0;
};
static Params P;

struct Model {
  bool stop[64];
  float lo[3][4097];
  float stype[4];
  bool rbs = false;
  float pwm[RBSW][5];
  float lq[NSP];
  float pi = 0.0f;
  float rbsMax = 0.0f;
  float up[2][5];  // unused
};

struct Node {
  int l, r;        // forward coordinates, 0-based inclusive
  float w;         // weight used in DP
  int a, e;        // strand coordinates: start, stop codon position (or end if open)
  uint8_t strand, type, open3;
  float cod, ss;
};

static inline int codonAt(const uint8_t* s, int i) {
  int a = s[i], b = s[i + 1], c = s[i + 2];
  if ((a | b | c) & 4) return -1;
  return a * 16 + b * 4 + c;
}
static inline int startType(int cd) {
  if (cd == ATG) return ST_ATG;
  if (cd == GTG) return ST_GTG;
  if (cd == TTG) return ST_TTG;
  return -1;
}

static void computeH(const vector<uint8_t>& s, vector<uint16_t>& H) {
  int n = (int)s.size();
  H.assign(n, 4096);
  unsigned h = 0;
  int valid = 0;
  for (int j = 0; j < n; j++) {
    if (s[j] > 3) {
      valid = 0;
      h = 0;
      continue;
    }
    h = ((h << 2) | s[j]) & 4095u;
    if (++valid >= 6) H[j] = (uint16_t)h;
  }
}

// ---------------------------------------------------------------- Markov
// Interpolated order-5 Markov chain: log P(base | 5 previous bases).
static void markovLogP(const double* cnt, double A, double* out) {
  // c_k[x] for (k+1)-mers: marginalise the hexamer counts over the oldest bases
  vector<double> prev(4), cur;
  {
    double c0[4] = {0, 0, 0, 0}, N = 0;
    for (int x = 0; x < 4096; x++) c0[x & 3] += cnt[x];
    for (int b = 0; b < 4; b++) N += c0[b];
    for (int b = 0; b < 4; b++) prev[b] = (c0[b] + 1.0) / (N + 4.0);
  }
  for (int k = 1; k <= 5; k++) {
    int size = 1 << (2 * (k + 1));
    vector<double> ck(size, 0.0);
    for (int x = 0; x < 4096; x++) ck[x & (size - 1)] += cnt[x];
    cur.assign(size, 0.0);
    int lowmask = (1 << (2 * k)) - 1;
    for (int ctx = 0; ctx < size / 4; ctx++) {
      double n = ck[ctx * 4] + ck[ctx * 4 + 1] + ck[ctx * 4 + 2] + ck[ctx * 4 + 3];
      for (int b = 0; b < 4; b++) {
        int x = ctx * 4 + b;
        cur[x] = (ck[x] + A * prev[x & lowmask]) / (n + A);
      }
    }
    prev.swap(cur);
  }
  for (int x = 0; x < 4096; x++) out[x] = log(prev[x]);
}

// ---------------------------------------------------------------- RBS
static inline float rbsLLR(const uint8_t* s, int a, const Model& M) {
  double sum = 0;
  for (int t = 0; t < NSP; t++) {
    int p = a - (RBSW + 3 + t);
    if (p < 0) break;
    float S = M.lq[t];
    for (int k = 0; k < RBSW; k++) S += M.pwm[k][s[p + k]];
    sum += exp((double)S);
  }
  return (float)log(1.0 - M.pi + M.pi * sum);
}

// ---------------------------------------------------------------- prediction
struct Scratch {
  vector<float> cs;
  vector<double> ps;
  vector<Node> nodes;
  vector<int> byR, prev;
  vector<double> dp;
  vector<pair<int, int>> st;
  vector<Node> tmp;
};

static double predictContig(const Contig& c, const Model& M, vector<Node>* out) {
  static thread_local Scratch sc;
  int n = c.n;
  sc.nodes.clear();
  if (n < 30) {
    if (out) out->clear();
    return 0;
  }
  sc.cs.resize(n + 3);
  sc.ps.resize(n + 6);
  for (int strand = 0; strand < 2; strand++) {
    const uint8_t* s = c.s[strand].data();
    const uint16_t* H = c.H[strand].data();
    float* cs = sc.cs.data();
    double* ps = sc.ps.data();
    const float *l0 = M.lo[0], *l1 = M.lo[1], *l2 = M.lo[2];
    for (int i = 0; i + 3 <= n; i++) cs[i] = l0[H[i]] + l1[H[i + 1]] + l2[H[i + 2]];
    ps[0] = ps[1] = ps[2] = 0;
    for (int i = 0; i + 3 <= n; i++) ps[i + 3] = ps[i] + cs[i];
    for (int f = 0; f < 3; f++) {
      auto& st = sc.st;
      st.clear();
      bool leftOpen = true;
      auto finalize = [&](int e, bool closed) {
        int extra = closed ? 3 : 0;
        auto& tmp = sc.tmp;
        tmp.clear();
        float bestW = 0;
        int bestLen = 0;
        for (auto& pr : st) {
          int a = pr.first, ty = pr.second;
          int len = e - a + extra;
          bool edge = (ty == ST_EDGE) || !closed;
          if (len < (edge ? P.minLenEdge : P.minLen)) continue;
          float cod = (float)(ps[e] - ps[a]);
          float ss = (float)(P.stW * M.stype[ty]);
          float w = cod + ss - (float)(ty == ST_EDGE ? P.Tedge : P.T) + (float)(P.lenBonus * len);
          if (ty != ST_EDGE && M.rbs) {
            if (w + P.rbsW * M.rbsMax <= 0) continue;
            float r = (float)(P.rbsW * rbsLLR(s, a, M));
            ss += r;
            w += r;
          }
          if (w > bestW) {
            bestW = w;
            bestLen = len;
          }
          Node nd;
          nd.a = a;
          nd.e = e;
          nd.strand = (uint8_t)strand;
          nd.type = (uint8_t)ty;
          nd.open3 = closed ? 0 : 1;
          nd.cod = cod;
          nd.ss = ss;
          nd.w = w;
          int end = e + extra;  // exclusive, strand coords
          if (strand == 0) {
            nd.l = a;
            nd.r = end - 1;
          } else {
            nd.l = n - end;
            nd.r = n - 1 - a;
          }
          tmp.push_back(nd);
        }
        if (bestW <= 0) return;
        if (tmp.size() > 150) {  // repeats: keep the best-scoring starts only
          nth_element(tmp.begin(), tmp.begin() + 150, tmp.end(),
                      [](const Node& x, const Node& y) { return x.w > y.w; });
          tmp.resize(150);
        }
        for (auto& nd : tmp) {
          int len = nd.r - nd.l + 1;
          if (len > bestLen && P.upBonus > 0 && nd.type != ST_EDGE) {
            // mild preference for the longer alternative; never above the best plain score
            float d = (float)(len - bestLen);
            nd.w = min(nd.w + min((float)P.upBonus * d, (float)P.upCap), bestW + 1e-4f * d);
          }
          if (nd.w > 0) sc.nodes.push_back(nd);
        }
      };
      int i = f;
      for (; i + 3 <= n; i += 3) {
        int cd = codonAt(s, i);
        if (cd >= 0 && M.stop[cd]) {
          finalize(i, true);
          st.clear();
          leftOpen = false;
          continue;
        }
        if (leftOpen && i == f)
          st.emplace_back(i, ST_EDGE);
        else if (cd >= 0) {
          int ty = startType(cd);
          if (ty >= 0) st.emplace_back(i, ty);
        }
      }
      finalize(i, false);
    }
  }
  // ---- DP: best chain of genes with limited overlaps
  auto& nodes = sc.nodes;
  int N = (int)nodes.size();
  if (VERBOSE >= 3 && out)
    for (auto& nd : nodes)
      fprintf(stderr, "NODE\t%s\t%d\t%d\t%c\t%.2f\t%.2f\t%.2f\n", c.name.c_str(), nd.l + 1, nd.r + 1,
              nd.strand ? '-' : '+', nd.w, nd.cod, nd.ss);
  if (N == 0) {
    if (out) out->clear();
    return 0;
  }
  sort(nodes.begin(), nodes.end(), [](const Node& x, const Node& y) {
    if (x.l != y.l) return x.l < y.l;
    return x.r < y.r;
  });
  sc.byR.resize(N);
  for (int i = 0; i < N; i++) sc.byR[i] = i;
  sort(sc.byR.begin(), sc.byR.end(), [&](int x, int y) {
    if (nodes[x].r != nodes[y].r) return nodes[x].r < nodes[y].r;
    return x < y;
  });
  sc.dp.assign(N, 0.0);
  sc.prev.assign(N, -1);
  const int maxOv = max(P.ovSame, max(P.ovConv, P.ovDiv));
  double runBest = 0;
  int runIdx = -1, p = 0;
  double tot = 0;
  int totIdx = -1;
  for (int i = 0; i < N; i++) {
    const Node& ni = nodes[i];
    while (p < N && nodes[sc.byR[p]].r < ni.l) {
      int j = sc.byR[p];
      if (sc.dp[j] > runBest) {
        runBest = sc.dp[j];
        runIdx = j;
      }
      p++;
    }
    double best = runBest;
    int bidx = runIdx;
    if (P.opB > 0) {
      // same-strand neighbour at operon distance: small bonus
      for (int q = p - 1; q >= 0; q--) {
        int j = sc.byR[q];
        const Node& nj = nodes[j];
        int gap = ni.l - nj.r - 1;
        if (gap >= P.opGap) break;
        if (nj.strand != ni.strand) continue;
        double cand = sc.dp[j] + P.opB * (1.0 - (double)gap / P.opGap);
        if (cand > best) {
          best = cand;
          bidx = j;
        }
      }
    }
    int rlim = ni.l + maxOv - 1;
    for (int q = p; q < N; q++) {
      int j = sc.byR[q];
      const Node& nj = nodes[j];
      if (nj.r > rlim) break;
      if (nj.l >= ni.l || nj.r >= ni.r) continue;
      int ov = nj.r - ni.l + 1;
      int lim;
      if (nj.strand == ni.strand)
        lim = P.ovSame;
      else if (nj.strand == 0)
        lim = P.ovConv;  // -> <-
      else
        lim = P.ovDiv;   // <- ->
      if (ov > lim) continue;
      double cand = sc.dp[j] - P.ovPen * ov + (nj.strand == ni.strand ? P.opB : 0.0);
      if (cand > best) {
        best = cand;
        bidx = j;
      }
    }
    sc.dp[i] = ni.w + best;
    sc.prev[i] = bidx;
    if (sc.dp[i] > tot) {
      tot = sc.dp[i];
      totIdx = i;
    }
  }
  if (out) {
    out->clear();
    for (int i = totIdx; i >= 0; i = sc.prev[i]) out->push_back(nodes[i]);
    reverse(out->begin(), out->end());
  }
  return tot;
}

static double predictAll(const vector<Contig>& C, const vector<int>& idx, const Model& M,
                         vector<vector<Node>>* genes) {
  vector<double> tot(idx.size(), 0.0);
  if (genes) genes->assign(idx.size(), {});
  parfor((int)idx.size(), [&](int k) {
    tot[k] = predictContig(C[idx[k]], M, genes ? &(*genes)[k] : nullptr);
  });
  double t = 0;
  for (double x : tot) t += x;
  return t;
}

// ---------------------------------------------------------------- training
struct LOrf {
  int len, ci, strand, a, e;
};

static void collectLongOrfs(const Contig& c, int ci, const bool* stop, int minNt,
                            vector<LOrf>& out) {
  int n = c.n;
  for (int strand = 0; strand < 2; strand++) {
    const uint8_t* s = c.s[strand].data();
    for (int f = 0; f < 3; f++) {
      int first = -1;
      bool leftOpen = true;
      int i = f;
      for (; i + 3 <= n; i += 3) {
        int cd = codonAt(s, i);
        if (cd >= 0 && stop[cd]) {
          if (first >= 0 && i - first >= minNt) out.push_back({i - first, ci, strand, first, i});
          first = -1;
          leftOpen = false;
          continue;
        }
        if (first < 0) {
          if (leftOpen && i == f)
            first = i;
          else if (cd >= 0 && startType(cd) >= 0)
            first = i;
        }
      }
      if (first >= 0 && i - first >= minNt) out.push_back({i - first, ci, strand, first, i});
    }
  }
}

static void addCoding(const Contig& c, int strand, int a, int e, double (*cnt)[4096]) {
  const uint16_t* H = c.H[strand].data();
  int fp = 0;
  for (int j = a; j < e; j++) {
    unsigned h = H[j];
    if (h < 4096) cnt[fp][h] += 1.0;
    if (++fp == 3) fp = 0;
  }
}

static void buildLo(Model& M, double (*cnt)[4096], const double* bgLogP) {
  double lp[4096];
  for (int f = 0; f < 3; f++) {
    markovLogP(cnt[f], P.A, lp);
    for (int x = 0; x < 4096; x++) M.lo[f][x] = (float)(lp[x] - bgLogP[x]);
    M.lo[f][4096] = 0.0f;
  }
}

struct StartSite {
  int ci, strand, a;
};

static void trainRBS(const vector<Contig>& C, const vector<StartSite>& sites, Model& M) {
  M.rbs = false;
  if (!P.useRbs || sites.size() < 20) return;
  // background: composition of the upstream windows
  double bg[4] = {1, 1, 1, 1};
  for (auto& st : sites) {
    const uint8_t* s = C[st.ci].s[st.strand].data();
    for (int j = max(0, st.a - 20); j < st.a; j++)
      if (s[j] < 4) bg[s[j]] += 1;
  }
  double bs = bg[0] + bg[1] + bg[2] + bg[3];
  for (int b = 0; b < 4; b++) bg[b] /= bs;
  static const int seed[RBSW] = {0, 2, 2, 0, 2, 2};  // AGGAGG (anti-SD complement)
  double pw[RBSW][4], q[NSP], pi = 0.5;
  for (int k = 0; k < RBSW; k++)
    for (int b = 0; b < 4; b++) pw[k][b] = (b == seed[k]) ? 0.7 : 0.1;
  for (int t = 0; t < NSP; t++) q[t] = 1.0 / NSP;
  for (int it = 0; it < 10; it++) {
    float lpw[RBSW][5];
    for (int k = 0; k < RBSW; k++) {
      for (int b = 0; b < 4; b++) lpw[k][b] = (float)log(pw[k][b] / bg[b]);
      lpw[k][4] = 0;
    }
    double cn[RBSW][4], cq[NSP], cpi = 0;
    for (int k = 0; k < RBSW; k++)
      for (int b = 0; b < 4; b++) cn[k][b] = 2.0 * bg[b];
    for (int t = 0; t < NSP; t++) cq[t] = 0.5;
    for (auto& st : sites) {
      const uint8_t* s = C[st.ci].s[st.strand].data();
      double e[NSP], sum = 0;
      for (int t = 0; t < NSP; t++) {
        int p = st.a - (RBSW + 3 + t);
        e[t] = 0;
        if (p < 0) continue;
        double S = 0;
        for (int k = 0; k < RBSW; k++) S += lpw[k][s[p + k]];
        e[t] = q[t] * exp(S);
        sum += e[t];
      }
      double den = 1.0 - pi + pi * sum;
      double post = pi * sum / den;
      cpi += post;
      if (sum <= 0) continue;
      for (int t = 0; t < NSP; t++) {
        if (e[t] <= 0) continue;
        double r = pi * e[t] / den;
        cq[t] += r;
        int p = st.a - (RBSW + 3 + t);
        for (int k = 0; k < RBSW; k++)
          if (s[p + k] < 4) cn[k][s[p + k]] += r;
      }
    }
    for (int k = 0; k < RBSW; k++) {
      double tt = cn[k][0] + cn[k][1] + cn[k][2] + cn[k][3];
      for (int b = 0; b < 4; b++) pw[k][b] = cn[k][b] / tt;
    }
    double tq = 0;
    for (int t = 0; t < NSP; t++) tq += cq[t];
    for (int t = 0; t < NSP; t++) q[t] = cq[t] / tq;
    pi = min(0.95, max(0.02, cpi / sites.size()));
  }
  M.rbs = true;
  M.pi = (float)pi;
  float mx = 0;
  for (int k = 0; k < RBSW; k++) {
    float best = -1e9;
    for (int b = 0; b < 4; b++) {
      M.pwm[k][b] = (float)log(pw[k][b] / bg[b]);
      best = max(best, M.pwm[k][b]);
    }
    M.pwm[k][4] = 0;
    mx += best;
  }
  float mq = -1e9;
  for (int t = 0; t < NSP; t++) {
    M.lq[t] = (float)log(q[t]);
    mq = max(mq, M.lq[t]);
  }
  // upper bound of the LLR: all spacers cannot be maximal together, but be safe
  M.rbsMax = (float)log(1.0 - pi + pi * NSP * exp((double)mx + mq));
  if (VERBOSE) {
    fprintf(stderr, "  RBS pi=%.2f consensus=", pi);
    for (int k = 0; k < RBSW; k++) {
      int bb = 0;
      for (int b = 1; b < 4; b++)
        if (pw[k][b] > pw[k][bb]) bb = b;
      fprintf(stderr, "%c(%.2f)", "ACGT"[bb], pw[k][bb]);
    }
    fprintf(stderr, " spacer:");
    for (int t = 0; t < NSP; t++) fprintf(stderr, " %.2f", q[t]);
    fprintf(stderr, "\n");
  }
}

static void setStop(bool* stop, int code) {
  for (int i = 0; i < 64; i++) stop[i] = false;
  stop[TAA] = true;
  if (code != 2) stop[TAG] = true;
  if (code != 1) stop[TGA] = true;
}

// Train a model on a set of contigs. Returns the model; if init is given the long-ORF
// bootstrap is skipped.
static Model trainCluster(const vector<Contig>& C, const vector<int>& idx, int code,
                          const Model* init, int iters) {
  Model M;
  memset(&M, 0, sizeof(M));
  setStop(M.stop, code);
  // background: all hexamers on both strands
  vector<double> bgc(4096, 0.5);
  double base[4] = {1, 1, 1, 1};
  long total = 0;
  for (int ci : idx) {
    const Contig& c = C[ci];
    total += c.n;
    for (int strand = 0; strand < 2; strand++) {
      const uint16_t* H = c.H[strand].data();
      for (int j = 0; j < c.n; j++)
        if (H[j] < 4096) bgc[H[j]] += 1.0;
    }
  }
  for (int x = 0; x < 4096; x++) base[x & 3] += bgc[x];
  double bsum = base[0] + base[1] + base[2] + base[3];
  for (int b = 0; b < 4; b++) base[b] /= bsum;
  double bgLogP[4096];
  markovLogP(bgc.data(), P.A, bgLogP);

  static double cnt[3][4096];
  static thread_local int dummy;
  (void)dummy;
  vector<vector<double>> cntv(3, vector<double>(4096, 0.0));
  auto cntp = (double (*)[4096])malloc(sizeof(double) * 3 * 4096);
  (void)cnt;

  if (init) {
    M = *init;
    setStop(M.stop, code);
  } else {
    // ---- bootstrap from long ORFs
    double pstop = 0;
    for (int cd = 0; cd < 64; cd++)
      if (M.stop[cd]) pstop += base[cd >> 4] * base[(cd >> 2) & 3] * base[cd & 3];
    double lminCod = min(300.0, max(60.0, 4.6 / max(1e-4, pstop)));
    vector<LOrf> orfs;
    long acc = 0;
    vector<LOrf> chosen;
    for (int attempt = 0; attempt < 6; attempt++) {
      int minNt = (int)(lminCod * 3);
      vector<vector<LOrf>> per(idx.size());
      parfor((int)idx.size(), [&](int k) { collectLongOrfs(C[idx[k]], k, M.stop, minNt, per[k]); });
      orfs.clear();
      for (auto& v : per) orfs.insert(orfs.end(), v.begin(), v.end());
      sort(orfs.begin(), orfs.end(), [](const LOrf& x, const LOrf& y) {
        if (x.len != y.len) return x.len > y.len;
        if (x.ci != y.ci) return x.ci < y.ci;
        if (x.strand != y.strand) return x.strand < y.strand;
        return x.a < y.a;
      });
      vector<vector<uint8_t>> occ(idx.size());
      chosen.clear();
      acc = 0;
      for (auto& o : orfs) {
        const Contig& c = C[idx[o.ci]];
        auto& oc = occ[o.ci];
        if (oc.empty()) oc.assign(c.n, 0);
        int l = o.strand == 0 ? o.a : c.n - o.e, r = o.strand == 0 ? o.e : c.n - o.a;  // [l,r)
        int used = 0;
        for (int j = l; j < r; j++) used += oc[j];
        if (used * 5 >= (r - l)) continue;
        for (int j = l; j < r; j++) oc[j] = 1;
        chosen.push_back(o);
        acc += o.len;
      }
      if (acc >= min(30000L, total / 4) || lminCod <= 30.0) break;
      lminCod = max(30.0, lminCod * 0.7);
    }
    memset(cntp, 0, sizeof(double) * 3 * 4096);
    for (auto& o : chosen) addCoding(C[idx[o.ci]], o.strand, o.a, o.e, cntp);
    buildLo(M, cntp, bgLogP);
    M.stype[ST_ATG] = 0.7f;
    M.stype[ST_GTG] = -0.8f;
    M.stype[ST_TTG] = -1.2f;
    M.stype[ST_EDGE] = 0.0f;
    M.rbs = false;
    if (VERBOSE)
      fprintf(stderr, "  bootstrap: %zu long ORFs, %ld nt (min %d codons) of %ld\n", chosen.size(),
              acc, (int)lminCod, total);
  }

  vector<vector<Node>> genes;
  for (int it = 0; it < iters; it++) {
    double tot = predictAll(C, idx, M, &genes);
    memset(cntp, 0, sizeof(double) * 3 * 4096);
    double nTrue[3] = {1, 1, 1}, nCand[3] = {1, 1, 1};
    vector<StartSite> sites;
    long ng = 0, cl = 0;
    for (size_t k = 0; k < idx.size(); k++) {
      const Contig& c = C[idx[k]];
      for (auto& g : genes[k]) {
        ng++;
        cl += g.e - g.a;
        addCoding(c, g.strand, g.a, g.e, cntp);
        if (g.type == ST_EDGE) continue;
        nTrue[g.type] += 1;
        if (g.a >= 20) sites.push_back({idx[k], g.strand, g.a});
        const uint8_t* s = c.s[g.strand].data();
        // candidates of the same ORF: upstream until a stop, downstream until the gene end
        for (int i = g.a - 3; i >= 0; i -= 3) {
          int cd = codonAt(s, i);
          if (cd < 0) continue;
          if (M.stop[cd]) break;
          int ty = startType(cd);
          if (ty >= 0) nCand[ty] += 1;
        }
        for (int i = g.a; i < g.e; i += 3) {
          int cd = codonAt(s, i);
          if (cd < 0) continue;
          int ty = startType(cd);
          if (ty >= 0) nCand[ty] += 1;
        }
      }
    }
    if (VERBOSE)
      fprintf(stderr, "  iter %d: total %.1f genes %ld coding %.3f\n", it, tot, ng,
              (double)cl / max(1L, total));
    if (cl < 600) break;  // nothing to learn from
    buildLo(M, cntp, bgLogP);
    double st = nTrue[0] + nTrue[1] + nTrue[2], sc = nCand[0] + nCand[1] + nCand[2];
    if (st > 30) {
      for (int t = 0; t < 3; t++) {
        double v = log((nTrue[t] / st) / (nCand[t] / sc));
        M.stype[t] = (float)max(-4.0, min(3.0, v));
      }
    }
    trainRBS(C, sites, M);
    if (VERBOSE)
      fprintf(stderr, "  stype ATG %.2f GTG %.2f TTG %.2f\n", M.stype[0], M.stype[1], M.stype[2]);
  }
  free(cntp);
  return M;
}

// Read-through statistic: for the genes ending at each stop type (0 TAA, 1 TGA, 2 TAG),
// count those whose next 15..60 in-frame codons behind the stop still score as coding.
// genes is indexed by contig id.
static void readThrough(const vector<Contig>& C, const vector<int>& idx,
                        const vector<vector<Node>>& genes, const Model& M, double* nX,
                        double* cX) {
  for (int i : idx) {
    const Contig& c = C[i];
    for (auto& g : genes[i]) {
      if (g.open3) continue;
      const uint8_t* s = c.s[g.strand].data();
      const uint16_t* H = c.H[g.strand].data();
      int sc = codonAt(s, g.e);
      int x = sc == TAA ? 0 : sc == TGA ? 1 : sc == TAG ? 2 : -1;
      if (x < 0) continue;
      int len = 0;
      double sum = 0;
      for (int j = g.e + 3; j + 3 <= c.n && len < 60; j += 3) {
        int cd = codonAt(s, j);
        if (cd >= 0 && cd != sc && (cd == TAA || cd == TAG || cd == TGA)) break;
        if (cd != sc) sum += M.lo[0][H[j]] + M.lo[1][H[j + 1]] + M.lo[2][H[j + 2]];
        len++;
      }
      nX[x] += 1;
      if (len >= 15 && sum > 0 && sum / len > 0.03) cX[x] += 1;
    }
  }
}

// ---------------------------------------------------------------- IO
static bool readFasta(const char* path, vector<Contig>& C) {
  FILE* f = fopen(path, "rb");
  if (!f) return false;
  static uint8_t map[256];
  for (int i = 0; i < 256; i++) map[i] = 4;
  map['A'] = map['a'] = 0;
  map['C'] = map['c'] = 1;
  map['G'] = map['g'] = 2;
  map['T'] = map['t'] = 3;
  map['U'] = map['u'] = 3;
  size_t cap = 1 << 16;
  char* line = (char*)malloc(cap);
  ssize_t len;
  Contig* cur = nullptr;
  while ((len = getline(&line, &cap, f)) > 0) {
    if (line[0] == '>') {
      C.emplace_back();
      cur = &C.back();
      int i = 1;
      while (i < len && !isspace((unsigned char)line[i])) i++;
      cur->name.assign(line + 1, i - 1);
      continue;
    }
    if (!cur) continue;
    for (ssize_t i = 0; i < len; i++) {
      unsigned char ch = (unsigned char)line[i];
      if (ch <= ' ') continue;
      cur->s[0].push_back(map[ch]);
    }
  }
  free(line);
  fclose(f);
  return true;
}

int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: frametrail genome.fna out.gff3 [threads] [key=value ...]\n");
    return 2;
  }
  if (argc > 3) NT = max(1, atoi(argv[3]));
  for (int i = 4; i < argc; i++) {
    string kv = argv[i];
    size_t eq = kv.find('=');
    if (eq == string::npos) continue;
    string k = kv.substr(0, eq);
    double v = atof(kv.c_str() + eq + 1);
    if (k == "T") P.T = P.Tbig = P.Tsmall = v;
    else if (k == "minLen") P.minLen = (int)v;
    else if (k == "minLenEdge") P.minLenEdge = (int)v;
    else if (k == "ovPen") P.ovPen = v;
    else if (k == "ovSame") P.ovSame = (int)v;
    else if (k == "ovConv") P.ovConv = (int)v;
    else if (k == "ovDiv") P.ovDiv = (int)v;
    else if (k == "A") P.A = v;
    else if (k == "iters") P.iters = (int)v;
    else if (k == "rbsW") P.rbsW = v;
    else if (k == "stW") P.stW = v;
    else if (k == "lenBonus") P.lenBonus = v;
    else if (k == "useRbs") P.useRbs = (int)v;
    else if (k == "code") P.forceCode = (int)v;
    else if (k == "mode") P.forceMode = (int)v;
    else if (k == "codeMargin") P.codeMargin = v;
    else if (k == "emRounds") P.emRounds = (int)v;
    else if (k == "Tfinal") P.Tfinal = v;
    else if (k == "Tedge") P.Tedge = v;
    else if (k == "K") P.K = (int)v;
    else if (k == "mixedCode") P.mixedCode = (int)v;
    else if (k == "opB") P.opB = v;
    else if (k == "opGap") P.opGap = (int)v;
    else if (k == "upBonus") P.upBonus = v;
    else if (k == "upCap") P.upCap = v;
    else if (k == "nearK") P.nearK = (int)v;
    else if (k == "Tsmall") P.Tsmall = v;
    else if (k == "v") VERBOSE = (int)v;
    else fprintf(stderr, "unknown option %s\n", k.c_str());
  }
  vector<Contig> C;
  if (!readFasta(argv[1], C)) {
    fprintf(stderr, "cannot read %s\n", argv[1]);
    return 1;
  }
  int nc = (int)C.size();
  parfor(nc, [&](int i) {
    Contig& c = C[i];
    c.n = (int)c.s[0].size();
    c.s[1].resize(c.n);
    long gc = 0, acgt = 0;
    for (int j = 0; j < c.n; j++) {
      uint8_t b = c.s[0][j];
      c.s[1][c.n - 1 - j] = b < 4 ? 3 - b : 4;
      if (b < 4) {
        acgt++;
        if (b == 1 || b == 2) gc++;
      }
    }
    c.acgt = acgt;
    c.gc = acgt ? (double)gc / acgt : 0.5;
    computeH(c.s[0], c.H[0]);
    computeH(c.s[1], c.H[1]);
  });
  long total = 0;
  double gcm = 0, gcv = 0;
  for (auto& c : C) {
    total += c.n;
    gcm += c.gc * c.n;
  }
  gcm /= max(1L, total);
  for (auto& c : C) gcv += (c.gc - gcm) * (c.gc - gcm) * c.n;
  double gcsd = sqrt(gcv / max(1L, total));
  double meanLen = nc ? (double)total / nc : 0;
  bool mixed = nc >= 50 && total >= 1500000 && gcsd >= (meanLen < 3000 ? 0.045 : 0.03);
  P.T = total < 300000 ? P.Tsmall : P.Tbig;
  if (P.forceMode >= 0) mixed = P.forceMode == 1;
  if (VERBOSE)
    fprintf(stderr, "contigs %d total %ld gc %.3f sd %.3f mode %s\n", nc, total, gcm, gcsd,
            mixed ? "mixed" : "single");

  vector<vector<Node>> genes(nc);
  int usedCode = 0;
  vector<vector<int>> mixCl;
  vector<Model> mixModels;
  if (!mixed) {
    vector<int> idx(nc);
    for (int i = 0; i < nc; i++) idx[i] = i;
    // Hypotheses: 0 standard stops, 1 TGA is sense (codes 4/25), 2 TAG is sense.
    double tots[3] = {0, 0, 0};
    vector<vector<Node>> gs[3];
    double nX[3] = {0, 0, 0}, cX[3] = {0, 0, 0};  // read-through statistic: TAA, TGA, TAG
    auto runHyp = [&](int code) {
      if (VERBOSE) fprintf(stderr, "code hypothesis %d\n", code);
      Model M = trainCluster(C, idx, code, nullptr, P.iters);
      tots[code] = predictAll(C, idx, M, &gs[code]);
      if (VERBOSE) fprintf(stderr, " final total %.1f\n", tots[code]);
      if (code == 0) {
        readThrough(C, idx, gs[0], M, nX, cX);
        if (VERBOSE)
          fprintf(stderr, " read-through: TAA %.0f/%.0f TGA %.0f/%.0f TAG %.0f/%.0f\n", cX[0], nX[0],
                  cX[1], nX[1], cX[2], nX[2]);
      }
    };
    if (P.forceCode >= 0) {
      runHyp(P.forceCode);
    } else if (NT >= 3) {
      int ntSave = NT;
      NT = max(1, NT / 3);  // three hypotheses side by side, each with a third of the threads
      vector<thread> th;
      for (int code = 0; code < 3; code++) th.emplace_back(runHyp, code);
      for (auto& t : th) t.join();
      NT = ntSave;
    } else {
      for (int code = 0; code < 3; code++) runHyp(code);
    }
    usedCode = P.forceCode >= 0 ? P.forceCode : 0;
    if (P.forceCode < 0) {
      double base = (cX[0] + 1.0) / (nX[0] + 4.0);
      double bestGain = 0;
      for (int code = 1; code < 3; code++) {
        double r = nX[code] > 0 ? cX[code] / nX[code] : 0.0;
        bool readThrough = cX[code] >= 3 && r >= 0.5 && r >= base + 0.25;
        double gain = tots[code] - tots[0];
        bool ok = (readThrough && gain > 0) || gain > fabs(tots[0]) * P.codeMargin + 10.0;
        if (ok && gain > bestGain) {
          bestGain = gain;
          usedCode = code;
        }
      }
    }
    genes.swap(gs[usedCode]);
  } else {
    // ---- mixed input: GC-ordered bins, one self-trained model per bin, hard EM
    int K = (int)max(2L, min(12L, total / 600000));
    if (P.K > 0) K = P.K;
    vector<int> order(nc);
    for (int i = 0; i < nc; i++) order[i] = i;
    sort(order.begin(), order.end(), [&](int x, int y) {
      if (C[x].gc != C[y].gc) return C[x].gc < C[y].gc;
      return x < y;
    });
    vector<vector<int>> cl(K);
    {
      long accl = 0;
      for (int i : order) {
        int k = (int)min((long)K - 1, accl * K / max(1L, total));
        cl[k].push_back(i);
        accl += C[i].n;
      }
    }
    vector<Model> models(K);
    vector<char> alive(K, 1);
    for (int k = 0; k < K; k++) {
      if (VERBOSE) fprintf(stderr, "cluster %d: %zu contigs\n", k, cl[k].size());
      models[k] = trainCluster(C, cl[k], 0, nullptr, P.iters);
    }
    vector<int> assign(nc, 0);
    for (int round = 0; round <= P.emRounds; round++) {
      bool last = round == P.emRounds;
      // GC centre of every cluster; a contig may only join one of the nearest clusters
      vector<double> centre(K, 0.0);
      for (int k = 0; k < K; k++) {
        double sl = 0, sg = 0;
        for (int i : cl[k]) {
          sl += C[i].n;
          sg += C[i].gc * C[i].n;
        }
        centre[k] = sl > 0 ? sg / sl : -1;
        if (sl <= 0) alive[k] = 0;
      }
      parfor(nc, [&](int i) {
        vector<Node> g, gb;
        double bs = -1;
        int bk = -1;
        vector<pair<double, int>> near;
        for (int k = 0; k < K; k++)
          if (alive[k]) near.emplace_back(fabs(C[i].gc - centre[k]), k);
        sort(near.begin(), near.end());
        if ((int)near.size() > P.nearK) near.resize(P.nearK);
        for (auto& pr : near) {
          int k = pr.second;
          double t = predictContig(C[i], models[k], last ? &g : nullptr);
          if (t > bs) {
            bs = t;
            bk = k;
            if (last) gb.swap(g);
          }
        }
        assign[i] = bk >= 0 ? bk : near.empty() ? 0 : near[0].second;
        if (last) genes[i].swap(gb);
      });
      if (last) {
        mixCl.assign(K, {});
        for (int i = 0; i < nc; i++) mixCl[assign[i]].push_back(i);
        mixModels = models;
        break;
      }
      for (int k = 0; k < K; k++) cl[k].clear();
      for (int i = 0; i < nc; i++) cl[assign[i]].push_back(i);
      long maxLen = 0;
      for (int k = 0; k < K; k++) {
        long len = 0;
        if (alive[k])
          for (int i : cl[k]) len += C[i].n;
        maxLen = max(maxLen, len);
      }
      for (int k = 0; k < K; k++) {
        if (!alive[k]) continue;
        long len = 0;
        for (int i : cl[k]) len += C[i].n;
        if (VERBOSE) fprintf(stderr, "round %d cluster %d: %zu contigs %ld nt\n", round, k, cl[k].size(), len);
        if (len < 100000 && len < maxLen) {
          alive[k] = 0;
          continue;
        }
        models[k] = trainCluster(C, cl[k], 0, &models[k], 2);
      }
    }
  }

  if (mixed && P.mixedCode) {
    // Guarded check per cluster: only if the read-through statistic of a cluster clearly
    // points to a reassigned stop codon is that cluster re-trained under the other stop set.
    for (int k = 0; k < (int)mixCl.size(); k++) {
      const vector<int>& mem = mixCl[k];
      if (mem.empty()) continue;
      double nX[3] = {0, 0, 0}, cX[3] = {0, 0, 0};
      readThrough(C, mem, genes, mixModels[k], nX, cX);
      double base = (cX[0] + 1.0) / (nX[0] + 4.0);
      if (VERBOSE)
        fprintf(stderr, "cluster %d read-through: TAA %.0f/%.0f TGA %.0f/%.0f TAG %.0f/%.0f\n", k,
                cX[0], nX[0], cX[1], nX[1], cX[2], nX[2]);
      double tot0 = -1;
      for (int code = 1; code < 3; code++) {
        double r = nX[code] > 0 ? cX[code] / nX[code] : 0.0;
        if (!(cX[code] >= 20 && r >= 0.5 && r >= base + 0.25)) continue;
        if (tot0 < 0) tot0 = predictAll(C, mem, mixModels[k], nullptr);
        Model M2 = trainCluster(C, mem, code, nullptr, P.iters);
        vector<vector<Node>> g2;
        double tot2 = predictAll(C, mem, M2, &g2);
        if (VERBOSE) fprintf(stderr, "cluster %d stop set %d: total %.1f vs %.1f\n", k, code, tot2, tot0);
        if (tot2 > tot0) {
          tot0 = tot2;
          for (size_t m = 0; m < mem.size(); m++) genes[mem[m]].swap(g2[m]);
          usedCode = code;
        }
      }
    }
  }
  // Fallback: never leave the output without a CDS row (tiny or odd inputs).
  {
    long closed = 0;
    for (auto& v : genes)
      for (auto& g : v) closed += !g.open3;
    if (closed == 0) {
      bool stop[64];
      setStop(stop, 0);
      LOrf best = {0, -1, 0, 0, 0};
      for (int i = 0; i < nc; i++) {
        vector<LOrf> v;
        collectLongOrfs(C[i], i, stop, 6, v);
        for (auto& o : v) {
          const Contig& c = C[i];
          if (o.e + 3 > c.n) continue;
          int cd = codonAt(c.s[o.strand].data(), o.e);
          if (cd < 0 || !stop[cd]) continue;
          if (o.len > best.len) best = o;
        }
      }
      if (best.ci >= 0) {
        const Contig& c = C[best.ci];
        Node nd;
        memset(&nd, 0, sizeof(nd));
        nd.a = best.a;
        nd.e = best.e;
        nd.strand = (uint8_t)best.strand;
        nd.type = ST_ATG;
        int end = best.e + 3;
        nd.l = best.strand == 0 ? best.a : c.n - end;
        nd.r = best.strand == 0 ? end - 1 : c.n - 1 - best.a;
        genes[best.ci].push_back(nd);
      }
    }
  }
  FILE* out = fopen(argv[2], "w");
  if (!out) {
    fprintf(stderr, "cannot write %s\n", argv[2]);
    return 1;
  }
  fprintf(out, "##gff-version 3\n# FrameTrail mode=%s stop_set=%d\n", mixed ? "mixed" : "single", usedCode);
  long ng = 0;
  static const char* tn[4] = {"ATG", "GTG", "TTG", "Edge"};
  for (int i = 0; i < nc; i++) {
    for (auto& g : genes[i]) {
      if (g.open3) continue;  // runs off the contig end without a stop: not reported
      ng++;
      fprintf(out, "%s\tFrameTrail\tCDS\t%d\t%d\t%.2f\t%c\t0\tID=g%ld;start_type=%s;cod=%.2f;sscore=%.2f;partial=%d0\n",
              C[i].name.c_str(), g.l + 1, g.r + 1, g.w, g.strand ? '-' : '+', ng, tn[g.type], g.cod,
              g.ss, g.type == ST_EDGE ? 1 : 0);
    }
  }
  fclose(out);
  if (VERBOSE) fprintf(stderr, "genes %ld code %d\n", ng, usedCode);
  return 0;
}
