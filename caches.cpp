#include <caches.h>

LyotCache buildLyotCache(
    long triNum,
    const std::vector<face>& faces_pupil,
    const std::vector<node>& nodes_pupil,
    double phi_i)
{
  LyotCache C;
  C.lyotTriIdx.reserve(triNum);

  // Collect Lyot triangles
  for (long iTri = 0; iTri < triNum; ++iTri) {
    if (faces_pupil[iTri].lyot) C.lyotTriIdx.push_back(iTri);
  }

  long N = (long)C.lyotTriIdx.size();
  C.rLyt.resize(N);
  C.wtLyt.resize(N);
  C.projLyt.resize(N);
  C.rMag.resize(N);

  const double cx = std::cos(phi_i);
  const double sx = std::sin(phi_i);

  #pragma omp parallel for schedule(static)
  for (long t = 0; t < N; ++t) {
    long iTri = C.lyotTriIdx[t];
    const face& tri = faces_pupil[iTri];

    nym::Vector<double,3> splxLyt; splxLyt = 1./3, 1./3, 1./3;
    nym::Vector<double,3> rLyt;
    double jacLyt = 0.0;
    tri_trans(splxLyt.data(), rLyt, tri, nodes_pupil, jacLyt);

    double wt = 1.0 * 0.5 * jacLyt;

    C.rLyt[t] = { rLyt[0], rLyt[1], rLyt[2] };
    C.wtLyt[t] = wt;
    C.projLyt[t] = rLyt[0]*cx + rLyt[1]*sx;
    C.rMag[t] = std::sqrt(rLyt[0]*rLyt[0] + rLyt[1]*rLyt[1] + rLyt[2]*rLyt[2]);
  }

  return C;
}

MaskQuadCache buildMaskQuadCache(
    int num_mask,
    int nplb,
    double mask_seg_len,
    const nym::Matrix<double>& plb,
    double pupil_radius /* R */,
    bool precomputeAk)
{
  MaskQuadCache C;
  C.num_mask = num_mask;
  C.nplb = nplb;

  long M = (long)num_mask * nplb;
  C.k.resize(M);
  C.wt.resize(M);
  C.jMfun.resize(M);
  C.coldofs.resize(M);
  if (precomputeAk) C.Ak.resize(M);

  for (int maskColIdx = 0; maskColIdx < num_mask; ++maskColIdx) {
    for (int jj = 0; jj < nplb; ++jj) {
      long m = (long)maskColIdx*nplb + jj;

      nym::Vector<double,2> splxMsk;
      splxMsk = plb.data(jj,0), 1.0 - plb.data(jj,0);

      double k = 0.0, jacMsk = 0.0;
      lin_trans_1D(splxMsk.data(), k, mask_seg_len, maskColIdx, jacMsk);

      double wt = plb.data(jj,1) * jacMsk;

      C.k[m] = k;
      C.wt[m] = wt;
      C.jMfun[m] = { splxMsk[0], splxMsk[1] };
      C.coldofs[m] = { (long)maskColIdx + 0, (long)maskColIdx + 1 };

      if (precomputeAk) {
        C.Ak[m] = pupil_radius * J1(pupil_radius * k);
      }
    }
  }

  return C;
}

PupilCache buildPupilCache(
    long num_pupil,
    int npqb,
    const std::vector<long>& pupil_faces,
    const std::vector<face>& faces_pupil,
    const std::vector<node>& nodes_pupil,
    const std::vector<dof_node>& dof_nodes_pupil,
    const nym::Matrix<double>& pqb)
{
  PupilCache C;
  C.num_pupil = num_pupil;
  C.npqb = npqb;

  long N = num_pupil * npqb;
  C.rPil.resize(N);
  C.wtPil.resize(N);
  C.jPfun.resize(N);
  C.pildofs.resize(N);

  #pragma omp parallel for schedule(static)
  for (long pIdx = 0; pIdx < num_pupil; ++pIdx) {
    long cIdx = pupil_faces[pIdx];

    std::array<long,3> dofs;
    for (int j = 0; j < 3; ++j) {
      dofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
    }

    for (int kk = 0; kk < npqb; ++kk) {
      long q = pIdx*npqb + kk;

      nym::Vector<double,3> splxPil;
      splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);

      nym::Vector<double,3> rPil;
      double jacPil = 0.0;
      tri_trans(splxPil.data(), rPil, faces_pupil[cIdx], nodes_pupil, jacPil);

      double wt = pqb.data(kk,3) * 0.5 * jacPil;

      // Best performance: write a fixed-size helper to avoid allocation
      std::vector<double> tmp;
      node_func_point(splxPil, 3, tmp);

      C.rPil[q] = { rPil[0], rPil[1], rPil[2] };
      C.wtPil[q] = wt;
      C.jPfun[q] = { tmp[0], tmp[1], tmp[2] };
      C.pildofs[q] = dofs;
    }
  }

  return C;
}

