// netmedr: nucleo en C++ para medidas de medicina de redes.
//
// La matriz de distancias se guarda como float (4 bytes) en un puntero
// externo, de modo que una red de 20.000 nodos ocupa 1,6 GB en lugar de los
// 3,2 GB que necesitaria un double de R.
//
// Las iteraciones del modelo nulo usan una semilla derivada del indice de
// iteracion (splitmix64), de modo que el resultado no depende del numero de
// hilos.

#include <Rcpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <vector>
#include <queue>
#include <string>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <limits>
#include <algorithm>
#include <utility>

using namespace Rcpp;

static const float NM_INF = std::numeric_limits<float>::infinity();

struct NMDist {
  int n;
  bool directed;
  std::string metric;
  std::vector<float> d;  // d[i * n + j] = distancia de i a j
};

typedef XPtr<NMDist> NMPtr;

// ---------------------------------------------------------------- generador

static inline uint64_t splitmix64(uint64_t x) {
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}

struct RNG {
  uint64_t s;
  explicit RNG(uint64_t seed) : s(splitmix64(seed)) {}
  inline uint64_t next() { s = splitmix64(s); return s; }
  inline int below(int m) { return static_cast<int>(next() % static_cast<uint64_t>(m)); }
};

static inline int nm_threads(int threads) {
#ifdef _OPENMP
  if (threads < 1) return 1;
  return threads;
#else
  (void) threads;
  return 1;
#endif
}

// ------------------------------------------------------------- distancias

// [[Rcpp::export(.nm_apsp)]]
SEXP nm_apsp(IntegerVector p, IntegerVector idx, NumericVector w, int n,
             bool weighted, bool directed, std::string metric, int threads) {
  NMDist* m = new NMDist;
  m->n = n;
  m->directed = directed;
  m->metric = metric;
  m->d.assign(static_cast<size_t>(n) * static_cast<size_t>(n), NM_INF);

  const int* pp = p.begin();
  const int* jj = idx.begin();
  const double* ww = weighted ? w.begin() : NULL;
  float* base = m->d.data();
  const int nt = nm_threads(threads);

#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(dynamic, 8)
#endif
  for (int s = 0; s < n; s++) {
    float* c = base + static_cast<size_t>(s) * static_cast<size_t>(n);
    if (!weighted) {
      std::vector<int> q;
      q.reserve(n);
      q.push_back(s);
      c[s] = 0.0f;
      for (size_t h = 0; h < q.size(); h++) {
        const int u = q[h];
        const float du = c[u];
        for (int k = pp[u]; k < pp[u + 1]; k++) {
          const int v = jj[k];
          if (c[v] == NM_INF) {
            c[v] = du + 1.0f;
            q.push_back(v);
          }
        }
      }
    } else {
      typedef std::pair<float, int> PQ;
      std::priority_queue<PQ, std::vector<PQ>, std::greater<PQ> > pq;
      c[s] = 0.0f;
      pq.push(PQ(0.0f, s));
      while (!pq.empty()) {
        const PQ t = pq.top();
        pq.pop();
        const int u = t.second;
        if (t.first > c[u]) continue;
        for (int k = pp[u]; k < pp[u + 1]; k++) {
          const int v = jj[k];
          const float nd = t.first + static_cast<float>(ww[k]);
          if (nd < c[v]) {
            c[v] = nd;
            pq.push(PQ(nd, v));
          }
        }
      }
    }
  }
  return NMPtr(m, true);
}

static NMDist* nm_get(SEXP xp) {
  NMPtr ptr(xp);
  if (!ptr) stop("El objeto de distancias es un puntero nulo. Se pierde al cerrar R: vuelva a calcularlo con nm_distances() o lealo con nm_read_distances().");
  return ptr.get();
}

// [[Rcpp::export(.nm_info)]]
List nm_info(SEXP xp) {
  NMDist* m = nm_get(xp);
  return List::create(_["n"] = m->n, _["directed"] = m->directed,
                      _["metric"] = m->metric);
}

// [[Rcpp::export(.nm_valid)]]
bool nm_valid(SEXP xp) {
  NMPtr ptr(xp);
  return static_cast<bool>(ptr);
}

// [[Rcpp::export(.nm_submatrix)]]
NumericMatrix nm_submatrix(SEXP xp, IntegerVector rows, IntegerVector cols) {
  NMDist* m = nm_get(xp);
  const int nr = rows.size(), nc = cols.size(), n = m->n;
  NumericMatrix out(nr, nc);
  for (int i = 0; i < nr; i++) {
    const float* r = m->d.data() + static_cast<size_t>(rows[i]) * static_cast<size_t>(n);
    for (int j = 0; j < nc; j++) out(i, j) = static_cast<double>(r[cols[j]]);
  }
  return out;
}

// [[Rcpp::export(.nm_write)]]
void nm_write(SEXP xp, std::string path) {
  NMDist* m = nm_get(xp);
  std::ofstream f(path.c_str(), std::ios::binary);
  if (!f) stop("No se puede escribir en '%s'.", path);
  const char magic[8] = {'N', 'M', 'D', 'I', 'S', 'T', '0', '1'};
  f.write(magic, 8);
  int32_t n = m->n, dir = m->directed ? 1 : 0;
  int32_t len = static_cast<int32_t>(m->metric.size());
  f.write(reinterpret_cast<char*>(&n), sizeof(int32_t));
  f.write(reinterpret_cast<char*>(&dir), sizeof(int32_t));
  f.write(reinterpret_cast<char*>(&len), sizeof(int32_t));
  f.write(m->metric.data(), len);
  f.write(reinterpret_cast<const char*>(m->d.data()),
          static_cast<std::streamsize>(m->d.size() * sizeof(float)));
  if (!f) stop("Fallo al escribir la matriz en '%s'.", path);
}

// [[Rcpp::export(.nm_read)]]
SEXP nm_read(std::string path) {
  std::ifstream f(path.c_str(), std::ios::binary);
  if (!f) stop("No se puede leer '%s'.", path);
  char magic[8];
  f.read(magic, 8);
  if (std::string(magic, 8) != "NMDIST01") stop("'%s' no es un archivo de distancias de netmedr.", path);
  int32_t n = 0, dir = 0, len = 0;
  f.read(reinterpret_cast<char*>(&n), sizeof(int32_t));
  f.read(reinterpret_cast<char*>(&dir), sizeof(int32_t));
  f.read(reinterpret_cast<char*>(&len), sizeof(int32_t));
  if (n <= 0 || len < 0) stop("Cabecera corrupta en '%s'.", path);
  std::string metric(len, '\0');
  if (len > 0) f.read(&metric[0], len);
  NMDist* m = new NMDist;
  m->n = n;
  m->directed = (dir == 1);
  m->metric = metric;
  m->d.assign(static_cast<size_t>(n) * static_cast<size_t>(n), NM_INF);
  f.read(reinterpret_cast<char*>(m->d.data()),
         static_cast<std::streamsize>(m->d.size() * sizeof(float)));
  if (!f) {
    delete m;
    stop("'%s' esta truncado.", path);
  }
  return NMPtr(m, true);
}

// ------------------------------------------------------------- puntuaciones

// Longitud media del camino minimo de T a S (AMSPL).
static inline double amspl(const NMDist& m, const std::vector<int>& T,
                           const std::vector<int>& S, bool exclude_self) {
  if (T.empty() || S.empty()) return R_NaN;
  const int n = m.n;
  const float* base = m.d.data();
  double acc = 0.0;
  int counted = 0;
  for (size_t i = 0; i < T.size(); i++) {
    const int t = T[i];
    const float* r = base + static_cast<size_t>(t) * static_cast<size_t>(n);
    float best = NM_INF;
    for (size_t j = 0; j < S.size(); j++) {
      const int s = S[j];
      if (exclude_self && s == t) continue;
      if (r[s] < best) best = r[s];
    }
    if (exclude_self && best == NM_INF) {
      bool only_self = (S.size() == 1 && S[0] == t);
      if (only_self) continue;
    }
    acc += static_cast<double>(best);
    counted++;
  }
  if (counted == 0) return R_NaN;
  return acc / static_cast<double>(counted);
}

// Distancia media al vecino mas proximo dentro del mismo conjunto.
static inline double sep_within(const NMDist& m, const std::vector<int>& A) {
  if (A.size() < 2) return R_NaN;
  const int n = m.n;
  const float* base = m.d.data();
  double acc = 0.0;
  for (size_t i = 0; i < A.size(); i++) {
    const float* r = base + static_cast<size_t>(A[i]) * static_cast<size_t>(n);
    float best = NM_INF;
    for (size_t j = 0; j < A.size(); j++) {
      if (i == j) continue;
      if (r[A[j]] < best) best = r[A[j]];
    }
    acc += static_cast<double>(best);
  }
  return acc / static_cast<double>(A.size());
}

static inline double sep_between(const NMDist& m, const std::vector<int>& A,
                                 const std::vector<int>& B) {
  const int n = m.n;
  const float* base = m.d.data();
  double acc = 0.0;
  for (size_t i = 0; i < A.size(); i++) {
    const float* r = base + static_cast<size_t>(A[i]) * static_cast<size_t>(n);
    float best = NM_INF;
    for (size_t j = 0; j < B.size(); j++)
      if (r[B[j]] < best) best = r[B[j]];
    acc += static_cast<double>(best);
  }
  return acc;
}

// Separacion de Menche et al. (2015).
static inline double separation(const NMDist& m, const std::vector<int>& A,
                                const std::vector<int>& B) {
  if (A.size() < 2 || B.size() < 2) return R_NaN;
  const double saa = sep_within(m, A);
  const double sbb = sep_within(m, B);
  const double sab = (sep_between(m, A, B) + sep_between(m, B, A)) /
                     static_cast<double>(A.size() + B.size());
  return sab - (saa + sbb) / 2.0;
}

// ------------------------------------------------------------ modelo nulo

// Extrae un conjunto aleatorio respetando el grupo (bucket) de cada nodo.
// T y S se extraen de forma independiente, como en NetMedPy: cada conjunto
// es sin reemplazo, pero pueden solaparse entre si.
static inline void sample_set(const std::vector<int>& S,
                              const std::vector<int>& bucket_of,
                              const std::vector<std::vector<int> >& buckets,
                              std::vector<int>& out, std::vector<char>& used,
                              RNG& rng, int& dup) {
  out.clear();
  out.reserve(S.size());
  for (size_t i = 0; i < S.size(); i++) {
    const std::vector<int>& b = buckets[bucket_of[S[i]]];
    const int bs = static_cast<int>(b.size());
    int v = -1;
    if (bs > 0) {
      for (int a = 0; a < 64; a++) {
        const int cand = b[rng.below(bs)];
        if (!used[cand]) { v = cand; break; }
      }
      if (v < 0) {
        for (int k = 0; k < bs; k++)
          if (!used[b[k]]) { v = b[k]; break; }
      }
      if (v < 0) { v = b[rng.below(bs)]; dup++; }
    }
    if (v < 0) continue;
    used[v] = 1;
    out.push_back(v);
  }
  for (size_t i = 0; i < out.size(); i++) used[out[i]] = 0;
}

// Comprueba que todos los indices estan en rango. Sin esto, un indice de base
// 1 que llegue desde R leeria memoria fuera de la matriz y devolveria
// distancias sin sentido en lugar de fallar.
static void validate_indices(const std::vector<int>& nodes,
                             const std::vector<int>& bof,
                             const std::vector<std::vector<int> >& bk, int n) {
  for (size_t i = 0; i < nodes.size(); i++)
    if (nodes[i] < 0 || nodes[i] >= n)
      stop("Indice de nodo fuera de rango (%d con %d nodos).", nodes[i], n);
  if (static_cast<int>(bof.size()) != n)
    stop("`bucket_of` tiene %d entradas y la red %d nodos.",
         static_cast<int>(bof.size()), n);
  for (size_t i = 0; i < bof.size(); i++)
    if (bof[i] < 0 || bof[i] >= static_cast<int>(bk.size()))
      stop("Indice de grupo fuera de rango (%d con %d grupos).",
           bof[i], static_cast<int>(bk.size()));
  for (size_t b = 0; b < bk.size(); b++)
    for (size_t k = 0; k < bk[b].size(); k++)
      if (bk[b][k] < 0 || bk[b][k] >= n)
        stop("El modelo nulo contiene un indice de nodo fuera de rango (%d con %d nodos).",
             bk[b][k], n);
}

static std::vector<std::vector<int> > as_buckets(List buckets) {
  std::vector<std::vector<int> > out(buckets.size());
  for (int i = 0; i < buckets.size(); i++) {
    IntegerVector b = buckets[i];
    out[i].assign(b.begin(), b.end());
  }
  return out;
}

// [[Rcpp::export(.nm_amspl)]]
double nm_amspl(SEXP xp, IntegerVector T, IntegerVector S, bool exclude_self) {
  NMDist* m = nm_get(xp);
  std::vector<int> t(T.begin(), T.end()), s(S.begin(), S.end());
  return amspl(*m, t, s, exclude_self);
}

// [[Rcpp::export(.nm_separation)]]
double nm_separation(SEXP xp, IntegerVector A, IntegerVector B) {
  NMDist* m = nm_get(xp);
  std::vector<int> a(A.begin(), A.end()), b(B.begin(), B.end());
  return separation(*m, a, b);
}

// score: 0 = proximidad asimetrica, 1 = proximidad simetrica, 2 = separacion
// [[Rcpp::export(.nm_null_dist)]]
List nm_null_dist(SEXP xp, IntegerVector T, IntegerVector S,
                  IntegerVector bucket_of, List buckets, int n_iter,
                  double seed, int threads, int score, bool exclude_self) {
  NMDist* m = nm_get(xp);
  const std::vector<int> t(T.begin(), T.end()), s(S.begin(), S.end());
  const std::vector<int> bof(bucket_of.begin(), bucket_of.end());
  const std::vector<std::vector<int> > bk = as_buckets(buckets);
  const uint64_t seed64 = static_cast<uint64_t>(seed);
  {
    std::vector<int> both(t);
    both.insert(both.end(), s.begin(), s.end());
    validate_indices(both, bof, bk, m->n);
  }

  double obs;
  if (score == 0) obs = amspl(*m, t, s, exclude_self);
  else if (score == 1) obs = (amspl(*m, t, s, exclude_self) + amspl(*m, s, t, exclude_self)) / 2.0;
  else obs = separation(*m, t, s);

  NumericVector null(n_iter);
  double* nullp = REAL(null);
  int dups = 0;
  const int nt = nm_threads(threads);

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) reduction(+ : dups)
#endif
  {
    std::vector<char> used_t(m->n, 0), used_s(m->n, 0);
    std::vector<int> rt, rs;
    int dup = 0;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n_iter; i++) {
      RNG rng(seed64 + static_cast<uint64_t>(i) * 0x100000001B3ULL);
      sample_set(t, bof, bk, rt, used_t, rng, dup);
      sample_set(s, bof, bk, rs, used_s, rng, dup);
      double v;
      if (score == 0) v = amspl(*m, rt, rs, exclude_self);
      else if (score == 1) v = (amspl(*m, rt, rs, exclude_self) + amspl(*m, rs, rt, exclude_self)) / 2.0;
      else v = separation(*m, rt, rs);
      nullp[i] = v;
    }
    dups += dup;
  }
  return List::create(_["observed"] = obs, _["null"] = null,
                      _["duplicates"] = dups);
}

// ------------------------------------------------------------------- LCC

// Tamano de la mayor componente conexa del subgrafo inducido por `nodes`.
static inline int lcc_size(const int* pp, const int* jj, int n,
                           const std::vector<int>& nodes,
                           std::vector<char>& inset, std::vector<char>& seen,
                           std::vector<int>& stack) {
  for (size_t i = 0; i < nodes.size(); i++) inset[nodes[i]] = 1;
  int best = 0;
  for (size_t i = 0; i < nodes.size(); i++) {
    const int start = nodes[i];
    if (seen[start]) continue;
    stack.clear();
    stack.push_back(start);
    seen[start] = 1;
    int size = 0;
    while (!stack.empty()) {
      const int u = stack.back();
      stack.pop_back();
      size++;
      for (int k = pp[u]; k < pp[u + 1]; k++) {
        const int v = jj[k];
        if (inset[v] && !seen[v]) { seen[v] = 1; stack.push_back(v); }
      }
    }
    if (size > best) best = size;
  }
  for (size_t i = 0; i < nodes.size(); i++) { inset[nodes[i]] = 0; seen[nodes[i]] = 0; }
  return best;
}

// [[Rcpp::export(.nm_lcc_size)]]
int nm_lcc_size(IntegerVector p, IntegerVector idx, int n, IntegerVector nodes) {
  std::vector<char> inset(n, 0), seen(n, 0);
  std::vector<int> stack;
  std::vector<int> nd(nodes.begin(), nodes.end());
  return lcc_size(p.begin(), idx.begin(), n, nd, inset, seen, stack);
}

// [[Rcpp::export(.nm_lcc_null)]]
List nm_lcc_null(IntegerVector p, IntegerVector idx, int n, IntegerVector nodes,
                 IntegerVector bucket_of, List buckets, int n_iter, double seed,
                 int threads) {
  const int* pp = p.begin();
  const int* jj = idx.begin();
  const std::vector<int> nd(nodes.begin(), nodes.end());
  const std::vector<int> bof(bucket_of.begin(), bucket_of.end());
  const std::vector<std::vector<int> > bk = as_buckets(buckets);
  const uint64_t seed64 = static_cast<uint64_t>(seed);
  validate_indices(nd, bof, bk, n);

  std::vector<char> inset(n, 0), seen(n, 0);
  std::vector<int> stack;
  const int obs = lcc_size(pp, jj, n, nd, inset, seen, stack);

  IntegerVector null(n_iter);
  int* nullp = INTEGER(null);
  int dups = 0;
  const int nt = nm_threads(threads);

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) reduction(+ : dups)
#endif
  {
    std::vector<char> is2(n, 0), sn2(n, 0), used(n, 0);
    std::vector<int> st2, rs;
    int dup = 0;
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n_iter; i++) {
      RNG rng(seed64 + static_cast<uint64_t>(i) * 0x100000001B3ULL);
      sample_set(nd, bof, bk, rs, used, rng, dup);
      nullp[i] = lcc_size(pp, jj, n, rs, is2, sn2, st2);
    }
    dups += dup;
  }
  return List::create(_["observed"] = obs, _["null"] = null,
                      _["duplicates"] = dups);
}

// [[Rcpp::export(.nm_has_openmp)]]
bool nm_has_openmp() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}

// ------------------------------------------------- metricas de difusion
//
// NetMedPy calcula estas metricas invirtiendo o exponenciando matrices
// densas, lo que para 18.600 nodos exige 2,6 GB y del orden de 6e12
// operaciones. Aqui se usan metodos iterativos y espectrales sobre la matriz
// dispersa, con el mismo resultado hasta la tolerancia pedida.

// Producto de la matriz de adyacencia por un vector, para la iteracion de
// Lanczos que se ejecuta desde R.
// [[Rcpp::export(.nm_spmv)]]
NumericVector nm_spmv(IntegerVector p, IntegerVector idx, NumericVector w,
                      NumericVector x, bool weighted) {
  const int n = p.size() - 1;
  NumericVector out(n);
  const int* pp = p.begin();
  const int* jj = idx.begin();
  const double* ww = weighted ? w.begin() : NULL;
  const double* xx = x.begin();
  double* oo = out.begin();
  for (int i = 0; i < n; i++) {
    double acc = 0.0;
    for (int k = pp[i]; k < pp[i + 1]; k++)
      acc += (weighted ? ww[k] : 1.0) * xx[jj[k]];
    oo[i] = acc;
  }
  return out;
}

// Suma de los pesos incidentes en cada nodo (grado, o fuerza si hay pesos).
static std::vector<double> node_strength(const int* pp, const double* ww,
                                         int n, bool weighted) {
  std::vector<double> s(n, 0.0);
  for (int u = 0; u < n; u++) {
    double acc = 0.0;
    for (int k = pp[u]; k < pp[u + 1]; k++) acc += weighted ? ww[k] : 1.0;
    s[u] = acc;
  }
  return s;
}

// Paseo aleatorio con reinicio. La fila s guarda el vector estacionario
// personalizado en s, es decir la masa de probabilidad que recibe cada nodo
// cuando el paseo reinicia siempre en s. Se resuelve por iteracion de punto
// fijo en vez de invertir la matriz: converge a razon (1 - restart) por paso.
// [[Rcpp::export(.nm_rwr)]]
List nm_rwr(IntegerVector p, IntegerVector idx, NumericVector w, int n,
            bool weighted, double restart, double tol, int max_iter,
            int threads) {
  if (restart <= 0.0 || restart >= 1.0)
    stop("`restart` debe estar entre 0 y 1 (sin incluirlos).");
  NMDist* m = new NMDist;
  m->n = n;
  m->directed = false;
  m->metric = "random_walk";
  m->d.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0f);

  const int* pp = p.begin();
  const int* jj = idx.begin();
  const double* ww = weighted ? w.begin() : NULL;
  const std::vector<double> stren = node_strength(pp, ww, n, weighted);
  std::vector<double> inv(n, 1.0);
  for (int u = 0; u < n; u++) inv[u] = (stren[u] > 0.0) ? 1.0 / stren[u] : 1.0;

  float* base = m->d.data();
  const double keep = 1.0 - restart;
  const int nt = nm_threads(threads);
  int worst = 0;
  int unconverged = 0;

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) reduction(max : worst) reduction(+ : unconverged)
#endif
  {
    std::vector<double> cur(n, 0.0), nxt(n, 0.0);
    int local_worst = 0, local_bad = 0;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
    for (int s = 0; s < n; s++) {
      std::fill(cur.begin(), cur.end(), 0.0);
      cur[s] = 1.0;
      int it = 0;
      bool ok = false;
      for (it = 0; it < max_iter; it++) {
        double diff = 0.0;
        for (int i = 0; i < n; i++) {
          double acc = 0.0;
          for (int k = pp[i]; k < pp[i + 1]; k++) {
            const int j = jj[k];
            acc += (weighted ? ww[k] : 1.0) * cur[j] * inv[j];
          }
          const double v = keep * acc + (i == s ? restart : 0.0);
          diff += std::fabs(v - cur[i]);
          nxt[i] = v;
        }
        cur.swap(nxt);
        if (diff < tol) { ok = true; break; }
      }
      if (!ok) local_bad++;
      if (it > local_worst) local_worst = it;
      float* row = base + static_cast<size_t>(s) * static_cast<size_t>(n);
      for (int t = 0; t < n; t++) row[t] = static_cast<float>(cur[t]);
    }
    worst = local_worst;
    unconverged += local_bad;
  }
  return List::create(_["ptr"] = NMPtr(m, true), _["iterations"] = worst,
                      _["unconverged"] = unconverged);
}

// Paseo aleatorio sesgado: divide cada entrada por la fuerza del nodo de
// destino y vuelve a normalizar la fila, de modo que penaliza a los nodos muy
// conectados.
// [[Rcpp::export(.nm_bias_rows)]]
void nm_bias_rows(SEXP xp, NumericVector strength, int threads) {
  NMDist* m = nm_get(xp);
  const int n = m->n;
  if (strength.size() != n) stop("`strength` no tiene un valor por nodo.");
  std::vector<double> inv(n, 1.0);
  for (int u = 0; u < n; u++) inv[u] = (strength[u] > 0.0) ? 1.0 / strength[u] : 1.0;
  float* base = m->d.data();
  const int nt = nm_threads(threads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static)
#endif
  for (int i = 0; i < n; i++) {
    float* row = base + static_cast<size_t>(i) * static_cast<size_t>(n);
    double sum = 0.0;
    for (int j = 0; j < n; j++) {
      const double v = static_cast<double>(row[j]) * inv[j];
      sum += v;
      row[j] = static_cast<float>(v);
    }
    if (sum > 0.0) {
      const double is = 1.0 / sum;
      for (int j = 0; j < n; j++) row[j] = static_cast<float>(row[j] * is);
    }
  }
  m->metric = "biased_random_walk";
}

// Comunicabilidad exacta a partir de su desarrollo espectral:
//   exp(A) = sum_k exp(lambda_k) v_k v_k^T
// Los pesos llegan ya divididos por exp(lambda_1), lo que evita el
// desbordamiento sin alterar el resultado: la constante aditiva que eso
// introduce en el logaritmo se cancela al normalizar entre el minimo y el
// maximo.
// [[Rcpp::export(.nm_comm_spectral)]]
SEXP nm_comm_spectral(NumericMatrix vectors, NumericVector weights, int threads) {
  const int n = vectors.nrow(), k = vectors.ncol();
  if (weights.size() != k) stop("Hay %d vectores y %d pesos.", k, weights.size());
  NMDist* m = new NMDist;
  m->n = n;
  m->directed = false;
  m->metric = "communicability";
  m->d.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0f);
  float* base = m->d.data();
  const double* vv = vectors.begin();
  const double* wt = weights.begin();
  const int nt = nm_threads(threads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) schedule(static)
#endif
  for (int i = 0; i < n; i++) {
    float* row = base + static_cast<size_t>(i) * static_cast<size_t>(n);
    for (int j = 0; j < n; j++) {
      double acc = 0.0;
      for (int t = 0; t < k; t++)
        acc += wt[t] * vv[i + t * n] * vv[j + t * n];
      row[j] = static_cast<float>(acc > 0.0 ? acc : 0.0);
    }
  }
  return NMPtr(m, true);
}

// Comunicabilidad sobre la adyacencia normalizada por el grado. Su radio
// espectral es 1, de modo que la serie de Taylor converge en pocos terminos y
// todos los autovalores contribuyen: a diferencia de la version cruda, no
// degenera en un producto de centralidades.
// [[Rcpp::export(.nm_comm_norm)]]
List nm_comm_norm(IntegerVector p, IntegerVector idx, NumericVector w, int n,
                  bool weighted, double tol, int max_terms, int threads) {
  NMDist* m = new NMDist;
  m->n = n;
  m->directed = false;
  m->metric = "communicability_normalized";
  m->d.assign(static_cast<size_t>(n) * static_cast<size_t>(n), 0.0f);

  const int* pp = p.begin();
  const int* jj = idx.begin();
  const double* ww = weighted ? w.begin() : NULL;
  const std::vector<double> stren = node_strength(pp, ww, n, weighted);
  std::vector<double> isq(n, 1.0);
  for (int u = 0; u < n; u++)
    isq[u] = (stren[u] > 0.0) ? 1.0 / std::sqrt(stren[u]) : 0.0;

  float* base = m->d.data();
  const int nt = nm_threads(threads);
  int worst = 0;

#ifdef _OPENMP
#pragma omp parallel num_threads(nt) reduction(max : worst)
#endif
  {
    std::vector<double> cur(n, 0.0), nxt(n, 0.0), acc(n, 0.0);
    int local_worst = 0;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 8)
#endif
    for (int s = 0; s < n; s++) {
      std::fill(cur.begin(), cur.end(), 0.0);
      std::fill(acc.begin(), acc.end(), 0.0);
      cur[s] = 1.0;
      acc[s] = 1.0;
      int term = 1;
      for (term = 1; term <= max_terms; term++) {
        double norm = 0.0;
        for (int i = 0; i < n; i++) {
          double a = 0.0;
          for (int kk = pp[i]; kk < pp[i + 1]; kk++) {
            const int j = jj[kk];
            a += (weighted ? ww[kk] : 1.0) * cur[j] * isq[j];
          }
          const double v = a * isq[i] / static_cast<double>(term);
          nxt[i] = v;
          norm += std::fabs(v);
        }
        for (int i = 0; i < n; i++) acc[i] += nxt[i];
        cur.swap(nxt);
        if (norm < tol) break;
      }
      if (term > local_worst) local_worst = term;
      float* row = base + static_cast<size_t>(s) * static_cast<size_t>(n);
      for (int t = 0; t < n; t++) row[t] = static_cast<float>(acc[t]);
    }
    worst = local_worst;
  }
  return List::create(_["ptr"] = NMPtr(m, true), _["terms"] = worst);
}

// Convierte una matriz de cercania en una de distancia:
//   D = 1 - (log C - min log C) / (max log C - min log C)
// Es la transformacion que usa NetMedPy. Las entradas nulas, cuyo logaritmo no
// es finito, reciben la distancia maxima en lugar de propagar un infinito que
// dejaria toda la matriz en NaN.
// [[Rcpp::export(.nm_log_minmax)]]
List nm_log_minmax(SEXP xp, int threads) {
  NMDist* m = nm_get(xp);
  const long long sz = static_cast<long long>(m->d.size());
  float* d = m->d.data();
  double lo = R_PosInf, hi = R_NegInf;
  const int nt = nm_threads(threads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) reduction(min : lo) reduction(max : hi) schedule(static)
#endif
  for (long long k = 0; k < sz; k++) {
    const float v = d[k];
    if (v > 0.0f) {
      const double l = std::log(static_cast<double>(v));
      d[k] = static_cast<float>(l);
      if (l < lo) lo = l;
      if (l > hi) hi = l;
    } else {
      d[k] = -std::numeric_limits<float>::infinity();
    }
  }
  const double range = hi - lo;
  if (!R_FINITE(range) || range <= 0.0)
    stop("Todas las cercanias son iguales o no finitas: no se puede normalizar.");
  long long floored = 0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(nt) reduction(+ : floored) schedule(static)
#endif
  for (long long k = 0; k < sz; k++) {
    const float l = d[k];
    if (!R_FINITE(static_cast<double>(l))) {
      d[k] = 1.0f;
      floored++;
    } else {
      // Se acota a [0, 1]: el redondeo a float puede sacar del intervalo por
      // unos pocos 1e-9 a las entradas que tocan el minimo o el maximo.
      double v = 1.0 - (static_cast<double>(l) - lo) / range;
      if (v < 0.0) v = 0.0;
      if (v > 1.0) v = 1.0;
      d[k] = static_cast<float>(v);
    }
  }
  return List::create(_["unreachable"] = static_cast<double>(floored),
                      _["log_min"] = lo, _["log_max"] = hi);
}

// [[Rcpp::export(.nm_set_metric)]]
void nm_set_metric(SEXP xp, std::string metric) {
  nm_get(xp)->metric = metric;
}
