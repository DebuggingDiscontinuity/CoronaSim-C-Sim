#include "mask.h"

//subroutine bvls ( m, n, a, b, bnd, x, rnorm, nsetp, w, index, ierr )
extern "C" void bvls_(long *m, long *n, double *a, double *b, double *bnd, double *x, double *rnorm, long *nsetp, double *w, long *index, long *ierr);
//subroutine bvls_report ( m, n, a, b, bnd, x, rnorm, nsetp, w, index, ierr )
extern "C" void bvls_report_(long *m, long *n, double *a, double *b, double *bnd, double *x, double *rnorm, long *nsetp, double *w, long *index, long *ierr);
//subroutine bvls_summary ( m, b, rnorm, nsetp, ierr )
extern "C" void bvls_summary_(long *m, double *b, double *rnorm, long *nsetp, long *ierr);

const double lower_bond =  0.0; //-1.0;
const double upper_bond =  1.0;

static long         s_dof_tot_mask, s_dof_tot_lyot, s_dof;
static alglib::real_2d_array s_A_real_matrix,s_A_imag_matrix;
static alglib::real_1d_array s_b_real_matrix, s_b_imag_matrix;

void mask::Initialize(params * ps)
{
  param = ps;

  mask_dim       = param->mask_dim;
  pupil_spectral = param->pupil_spectral;
  basis_order    = param->basis_order;

  // K0 is the radius of the mask.
  K0             = param->K0;
  K1             = param->K1;
  dim_tran       = param->dim_tran;
  ls_method      = param->least_square;
  ls_rcond       = param->ls_rcond;
  complex_opt    = param->complex_opt;

  // 0: No mask;
  // 1: flat-top mask;
  // 2: least-square optimized mask;
  // 3: Read mask result from file.
  mask_opt       = param->mask_opt;

  if (ls_method == 3) // Gauss-Newton
  {
    gn.paramOptimize.readParameters("solver.ini");
  }

  // 2-D mask problem or need to calculate the spectral distribution of pupil
  if (mask_dim == 2 || pupil_spectral == 1)
  {
    mask_file   = param->mask_file;
    //mask_region.assign(1,1);
    mask_region.resize(5); for (int ii=0;ii<5;++ii) mask_region[ii]=ii+1;
    //main_pre(mask_file, nodes_mask, faces_mask, domainId_mask, dim_tran, mask_region, mask_region);
  }

  // 1.5-D
  if (mask_dim == 0)  // 1.5-D in k
  {
    mask_seg     = param->mask_seg;
    mask_seg_len = K0 / mask_seg;
  }
  else if (mask_dim == 1)  // 1.5-D in phi
  {
    mask_seg        = param->mask_seg;
    mask_seg_len    = 2*M_PI / mask_seg;
    mask_charge_num = param->mask_charge;
    ampl_hold       = param->ampl_hold;
    force_phase     = param->force_phase;
  }

  // Setup Output Folder
  maskDirName = "VTK_All_Planes";
  struct stat myStat;
  if(stat(maskDirName.c_str(), &myStat) != 0)
  {
    if (((myStat.st_mode) & S_IFMT) == S_IFDIR)
    {} //maskDirName is present
    else
    {
      mkdir(maskDirName.c_str(), S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH);
    }
  }

}


void mask::Number_DoFs(long num_eig_calc)
{
  printf("\ninitializing mask dofs ...\n");fflush(stdout);

  if (mask_dim == 0) // 1.5-D mask problem in k
  {
    num_mask     = mask_seg;
    dof_tot_mask = mask_seg + 1;
    ld_mask = num_eig_calc;
  }

  else if (mask_dim == 1) // 1.5-D mask problem in phi
  {
    num_mask     = mask_seg;
    dof_tot_mask = mask_seg;
  }

  else if (mask_dim == 2) // 2-D mask problem
  {
    dof_nodes_mask.resize(nodes_mask.size());
    for (long i=0; i<nodes_mask.size(); ++i) {
      dof_nodes_mask[i].dof         = false;
      dof_nodes_mask[i].dofIdx      = -1;
      dof_nodes_mask[i].vertices[0] = -1;
      dof_nodes_mask[i].vertices[1] = -1;
    }

    dof_tot_mask = 0;

  

    // assign dofs
    for (long i = 0; i < faces_mask.size(); ++ i) {
      if (faces_mask[i].pupil) {
        for (long j = 0; j < 3; ++ j) {
          long gl_node = faces_mask[i].vertices[j];
          if (!dof_nodes_mask[gl_node].dof) {
            dof_nodes_mask[gl_node].dof    = true;
            dof_nodes_mask[gl_node].dofIdx = dof_tot_mask++;
          }

          gl_node = faces_mask[i].edge_midnodes[j];
          dof_nodes_mask[gl_node].vertices[0] = faces_mask[i].vertices[t_e2v[j][0]];
          dof_nodes_mask[gl_node].vertices[1] = faces_mask[i].vertices[t_e2v[j][1]];
        }
      }
    }

    long num_elems_mask = faces_mask.size();

    num_mask = 0;
    for (long rowIdx = 0; rowIdx < num_elems_mask; ++ rowIdx) if (faces_mask[rowIdx].pupil) ++num_mask;

    mask_faces.resize(num_mask); num_mask = 0;
    for (long rowIdx = 0; rowIdx < num_elems_mask; ++ rowIdx) if (faces_mask[rowIdx].pupil) mask_faces[num_mask++] = rowIdx;
  }

  if (pupil_spectral == 1) // 2-D mask problem
  {
    dof_nodes_mask_eval.resize(nodes_mask.size());
    for (long i=0; i<nodes_mask.size(); ++i) {
      dof_nodes_mask_eval[i].dof         = false;
      dof_nodes_mask_eval[i].dofIdx      = -1;
      dof_nodes_mask_eval[i].vertices[0] = -1;
      dof_nodes_mask_eval[i].vertices[1] = -1;
    }

    dof_tot_mask_eval = 0;

    // assign dofs
    for (long i = 0; i < faces_mask.size(); ++ i) {

      for (long j = 0; j < 3; ++ j) {
        long gl_node = faces_mask[i].vertices[j];
        if (!dof_nodes_mask_eval[gl_node].dof) {
          dof_nodes_mask_eval[gl_node].dof    = true;
          dof_nodes_mask_eval[gl_node].dofIdx = dof_tot_mask_eval++;
        }

        gl_node = faces_mask[i].edge_midnodes[j];
        dof_nodes_mask_eval[gl_node].vertices[0] = faces_mask[i].vertices[t_e2v[j][0]];
        dof_nodes_mask_eval[gl_node].vertices[1] = faces_mask[i].vertices[t_e2v[j][1]];
      }

    }


    long num_elems_mask = faces_mask.size();

    num_mask_eval = 0;
    for (long rowIdx = 0; rowIdx < num_elems_mask; ++ rowIdx) if (faces_mask[rowIdx].pupil) ++num_mask_eval;

    mask_faces.resize(num_mask_eval); num_mask_eval = 0;
    for (long rowIdx = 0; rowIdx < num_elems_mask; ++ rowIdx) if (faces_mask[rowIdx].pupil) mask_faces[num_mask_eval++] = rowIdx;
  }


  printf("\ntotal number of mask elements   = %d\n",num_mask);fflush(stdout);
  printf("total number of deg of freedom  = %d\n",dof_tot_mask);fflush(stdout);
}


void mask::Initialize_Pupil(long num_eig_calc, node *nodes_pl, face *faces_pl, long num_pl, long *pl_faces,
                            long dof_tot_pl, long dof_tot_ly, dof_node *dof_nodes_pl, double *eigV)
{
  num_eig = num_eig_calc;
  eigIdx  = num_eig_calc - 1;
  eig_Vec = eigV;

  nodes_pupil     = nodes_pl;
  faces_pupil     = faces_pl;

  num_pupil       = num_pl;
  pupil_faces     = pl_faces;

  dof_tot_pupil   = dof_tot_pl;
  dof_nodes_pupil = dof_nodes_pl;

  dof_tot_lyot    = dof_tot_ly;
  //std::cout << "Line 203 in mask: dof_tot_lyot = " << dof_tot_lyot << std::endl;

  if (pupil_spectral == 1) {
    sln_mask_eval = new std::complex<double>[dof_tot_mask_eval*num_eig];
  }
}

/*
void mask::Initialize_Lyot(long num_node_lt, node *nodes_lt, long num_face_lt, face *faces_lt, long num_lt, long *lt_faces,
                           long dof_tot_lt, dof_node *dof_nodes_lt, std::complex<double> *lyotV)
{
  num_nodes_lyot = num_node_lt;
  num_faces_lyot = num_face_lt;
  nodes_lyot     = nodes_lt;
  faces_lyot     = faces_lt;

  num_lyot       = num_lt;
  lyot_faces     = lt_faces;

  dof_tot_lyot   = dof_tot_lt;
  dof_nodes_lyot = dof_nodes_lt;

  sln_lyot       = lyotV;
}
*/

void mask::Allocate_Memory()
{

  if (param->mask_point_match == 0) nRows = dof_tot_pupil;
  else                              nRows = dof_tot_lyot;

  matSize_mask = nRows*dof_tot_mask;

  if      (mask_dim == 0) // 1.5-D mask problem in k
  {
    ld_mask      = num_eig;
    mat_mask_1Dk = new double[matSize_mask];
    rhs_mask_1Dk = new double[nRows];
    sln_mask_1Dk = new double[ld_mask*dof_tot_mask];
    mat_mask_1Dk_c = new std::complex<double>[matSize_mask];
    rhs_mask_1Dk_c = new std::complex<double>[nRows];
    sln_mask_1Dk_c = new std::complex<double>[ld_mask*dof_tot_mask];
  }
  else if (mask_dim == 1) // 1.5-D mask problem in phi
  {
    ld_mask        = num_eig;
    mat_mask_1Dphi = new std::complex<double>[matSize_mask];
    rhs_mask_1Dphi = new std::complex<double>[nRows];
    sln_mask_1Dphi = new std::complex<double>[ld_mask*dof_tot_mask];
  }
  else if (mask_dim == 2) // 2-D mask problem
  {
    mat_mask = new std::complex<double>[matSize_mask];
    rhs_mask = new std::complex<double>[nRows];
    sln_mask = new std::complex<double>[dof_tot_mask];
  }
}


void mask::Matrix_Assembly_1D_k(long eIdxIpt)
{
  printf("\nstart 1D_k mask matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  eigIdx = eIdxIpt;

  for (long ii = 0; ii < matSize_mask;  ++ ii) mat_mask_1Dk[ii] = 0.0;
  for (long ii = 0; ii < dof_tot_pupil; ++ ii) rhs_mask_1Dk[ii] = 0.0;

  long progressCnt = 0, progress = 0;
  printf("Matrix Assembly:\n");fflush(stdout);

  // Matrix
  #pragma omp parallel for default(none) shared(std::cout,stdout,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/num_mask);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }

    long threadID = omp_get_thread_num();

    nym::Array<double,2>  jj_mat(dim_node,dim_node_1D);

    nym::Vector<double,3> splxFld, splxPil;       // simplex coordinate
    nym::Vector<double,2> splxSrc;                // simplex coordinate
    double                wtFld, wtSrc, wtPil;    // weights
    nym::Vector<double,3> rFld,  rPil;            // field position vector
    double                rSrc;                   // source position (k)
    std::vector<double>   jFfun,  jSfun,  jPfun;  // testing and basis functions
    double                jacFld, jacSrc, jacPil; // Jacobian
    std::vector<long>     rowdofs(dim_node), coldofs(dim_node_1D), pildofs(dim_node);

    //long colIdx = maskColIdx;
    for (long j=0; j<dim_node_1D; ++j) coldofs[j] = maskColIdx + j;

    for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

      long rowIdx = pupil_faces[pupilRowIdx];
      for (long j=0; j<dim_node; ++j) rowdofs[j] = dof_nodes_pupil[faces_pupil[rowIdx].vertices[j]].dofIdx;

      jj_mat = 0.0;

      for (long ii=0; ii<npqb; ++ii) {

        splxFld = pqb.data(ii,0), pqb.data(ii,1), pqb.data(ii,2);
        tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil,jacFld);
        wtFld = pqb.data(ii,3)*0.5*jacFld;
        node_func_point(splxFld, dim_node, jFfun);

        for (long jj=0; jj<nplb; ++jj) {

          splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
          lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
          wtSrc = plb.data(jj,1)*jacSrc;
          jSfun.resize(dim_node_1D);
          for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

          // =============================================================
          // Calculate the Hankel transform of pupil
          double kernel = 0.0;
          for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {

            long cIdx = pupil_faces[pIdx];

            for (long j=0; j<dim_node; ++j) {
              pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
              if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
            }

            for (long kk=0; kk<npqb; ++kk) {

              splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
              tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
              wtPil = pqb.data(kk,3)*0.5*jacPil;
              node_func_point(splxPil, dim_node, jPfun);

              double pilFunc = kernel_func(0,rFld,rPil,rSrc);

              for (long nn=0; nn<dim_node; ++nn)
              {
                kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
              }
            }
          }
          // =============================================================

          for (long mm=0; mm<dim_node; ++mm)
            for (long nn=0; nn<dim_node_1D; ++nn)
              jj_mat(mm,nn) += jFfun[mm]*jSfun[nn]*kernel*wtFld*wtSrc;
        }
      }

      //printf("\npupilRowIdx = %i ", pupilRowIdx);fflush(stdout);
      push_data_nonsymm(dof_tot_mask,dim_node,dim_node_1D,rowdofs.data(),coldofs.data(),jj_mat.data(),mat_mask_1Dk);
      //printf("\tdone.");fflush(stdout);

    }

  }

  progressCnt = 0, progress = 0;
  printf("\n\nRHS Assembly:\n");fflush(stdout);
  // RHS
  #pragma omp parallel for default(none) shared(std::cout,stdout,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/num_pupil);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }

    long threadID = omp_get_thread_num();

    long rowIdx = pupil_faces[pupilRowIdx];

    std::vector<double>   j_vec;
    nym::Vector<double,3> splxFld;  // simplex coordinate
    double                wtFld;    // weights
    nym::Vector<double,3> rFld;     // position vector
    std::vector<double>   jFfun;    // testing and basis functions
    double                jacFld;   // Jacobian
    std::vector<long>     rowdofs(dim_node);

    for (long j=0; j<dim_node; ++j) rowdofs[j] = dof_nodes_pupil[faces_pupil[rowIdx].vertices[j]].dofIdx;

    j_vec.assign(dim_node,0.0);

    for (long ii=0; ii<npqa; ++ii) {

      splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
      tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil,jacFld);
      wtFld = pqa.data(ii,3)*0.5*jacFld;
      node_func_point(splxFld, dim_node, jFfun);

      for (long mm=0; mm<dim_node; ++mm)
        for (long nn=0; nn<dim_node; ++nn)
          j_vec[mm] += jFfun[mm]*jFfun[nn]*eig_Vec[rowdofs[nn]*num_eig+eigIdx]*wtFld;

    }

    push_data_(dim_node,rowdofs.data(),j_vec.data(),rhs_mask_1Dk);

  }

  printf("\n\ntime for assembly: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Matrix_Assembly_1D_phi(long eIdxIpt)
{
  printf("\nstart 1D_phi mask matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  eigIdx = eIdxIpt;

  for (long ii = 0; ii < matSize_mask;  ++ ii) mat_mask_1Dphi[ii] = 0.0;
  for (long ii = 0; ii < dof_tot_pupil; ++ ii) rhs_mask_1Dphi[ii] = 0.0;

  long progressCnt = 0, progress = 0;
  printf("Matrix Assembly:\n");fflush(stdout);

  // Matrix
  #pragma omp parallel for default(none) shared(std::cout,stdout,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/num_mask);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }

    long threadID = omp_get_thread_num();

    nym::Array<std::complex<double>,2>  jj_mat(dim_node,dim_node_1D);

    nym::Vector<double,3> splxFld, splxPil;       // simplex coordinate
    nym::Vector<double,2> splxSrc;                // simplex coordinate
    double                wtFld, wtSrc, wtPil;    // weights
    nym::Vector<double,3> rFld,  rPil;            // field position vector
    double                rSrc;                   // source position (phi)
    std::vector<double>   jFfun,  jSfun,  jPfun;  // testing and basis functions
    double                jacFld, jacSrc, jacPil; // Jacobian
    std::vector<long>     rowdofs(dim_node), coldofs(dim_node_1D), pildofs(dim_node);

    //long colIdx = maskColIdx;
    for (long j=0; j<dim_node_1D; ++j) coldofs[j] = (maskColIdx + j) % num_mask;

    for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

      long rowIdx = pupil_faces[pupilRowIdx];
      for (long j=0; j<dim_node; ++j) rowdofs[j] = dof_nodes_pupil[faces_pupil[rowIdx].vertices[j]].dofIdx;

      jj_mat = 0.0;

      for (long ii=0; ii<npqb; ++ii) {

        splxFld = pqb.data(ii,0), pqb.data(ii,1), pqb.data(ii,2);
        tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil,jacFld);
        wtFld = pqb.data(ii,3)*0.5*jacFld;
        node_func_point(splxFld, dim_node, jFfun);

        for (long jj=0; jj<nplb; ++jj) {

          splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
          lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
          wtSrc = plb.data(jj,1)*jacSrc;
          jSfun.resize(dim_node_1D);
          for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

          // =============================================================
          // Calculate the kernal of integration
          std::complex<double> kernel = 0.0;
          for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {

            long cIdx = pupil_faces[pIdx];

            for (long j=0; j<dim_node; ++j) {
              pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
              if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
            }

            for (long kk=0; kk<npqb; ++kk) {

              splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
              tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
              wtPil = pqb.data(kk,3)*0.5*jacPil;
              node_func_point(splxPil, dim_node, jPfun);

              std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);

              for (long nn=0; nn<dim_node; ++nn)
              {
                kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
              }
            }
          }
          // =============================================================

          for (long mm=0; mm<dim_node; ++mm)
            for (long nn=0; nn<dim_node_1D; ++nn)
              jj_mat(mm,nn) += jFfun[mm]*jSfun[nn]*kernel*wtFld*wtSrc;
        }
      }

      //printf("\npupilRowIdx = %i ", pupilRowIdx);fflush(stdout);
      push_data_nonsymm(dof_tot_mask,dim_node,dim_node_1D,rowdofs.data(),coldofs.data(),jj_mat.data(),mat_mask_1Dphi);
      //printf("\tdone.");fflush(stdout);

    }

  }

  progressCnt = 0, progress = 0;
  printf("\n\nRHS Assembly:\n");fflush(stdout);
  // RHS
  #pragma omp parallel for default(none) shared(std::cout,stdout,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/num_pupil);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }

    long threadID = omp_get_thread_num();

    long rowIdx = pupil_faces[pupilRowIdx];

    std::vector<std::complex<double> > j_vec;
    nym::Vector<double,3> splxFld;  // simplex coordinate
    double                wtFld;    // weights
    nym::Vector<double,3> rFld;     // position vector
    std::vector<double>   jFfun;    // testing and basis functions
    double                jacFld;   // Jacobian
    std::vector<long>     rowdofs(dim_node);

    for (long j=0; j<dim_node; ++j) rowdofs[j] = dof_nodes_pupil[faces_pupil[rowIdx].vertices[j]].dofIdx;

    j_vec.assign(dim_node,0.0);

    for (long ii=0; ii<npqa; ++ii) {

      splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
      tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil,jacFld);
      wtFld = pqa.data(ii,3)*0.5*jacFld;
      node_func_point(splxFld, dim_node, jFfun);

      for (long mm=0; mm<dim_node; ++mm)
        for (long nn=0; nn<dim_node; ++nn)
          j_vec[mm] += jFfun[mm]*jFfun[nn]*eig_Vec[rowdofs[nn]*num_eig+eigIdx]*wtFld;

    }

    push_data_(dim_node,rowdofs.data(),j_vec.data(),rhs_mask_1Dphi);

  }

  printf("\n\ntime for assembly: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Matrix_Assembly_2D()
{
  printf("\nstart mask matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  for (long ii = 0; ii < matSize_mask;  ++ ii) mat_mask[ii] = std::complex<double>(0.0,0.0);
  for (long ii = 0; ii < dof_tot_pupil; ++ ii) rhs_mask[ii] = std::complex<double>(0.0,0.0);

  long progressCnt = 0, progress = 0;

  // Matrix
  #pragma omp parallel for default(none) shared(std::cout,stdout,ZJ,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/num_mask);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }

    long threadID = omp_get_thread_num();

    long colIdx = mask_faces[maskColIdx];

    nym::Array<std::complex<double>,2>  jj_mat(dim_node,dim_node);

    nym::Vector<double,3> splxFld, splxSrc;  // simplex coordinate
    double                wtFld,   wtSrc;    // weights
    nym::Vector<double,3> rFld,    rSrc;     // position vector
    std::vector<double>   jFfun,   jSfun;    // testing and basis functions
    double                jacFld,  jacSrc;   // Jacobian
    std::complex<double>  kernel;            // kernel of integration
    std::vector<long>     rowdofs(dim_node), coldofs(dim_node), pildofs(dim_node);

    for (long j=0; j<dim_node; ++j) coldofs[j] = dof_nodes_mask[faces_mask[colIdx].vertices[j]].dofIdx;

    // Calculate the Fourior transform of pupil
    std::vector<std::complex<double> > pupil_kernel;
    pupil_kernel.assign(npqa,std::complex<double>(0.0,0.0));

    for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {

      long cIdx = pupil_faces[pIdx];

      for (long j=0; j<dim_node; ++j) {
        pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
        if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
      }

      for (long ii=0; ii<npqa; ++ii) {

        splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
        tri_trans(splxFld.data(),rFld,faces_mask[colIdx],nodes_mask.data(),jacFld);

        for (long jj=0; jj<npqa; ++jj) {

          splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
          tri_trans(splxSrc.data(),rSrc,faces_pupil[cIdx],nodes_pupil,jacSrc);
          wtSrc = pqa.data(jj,3)*0.5*jacSrc;
          node_func_point(splxSrc, dim_node, jSfun);

          for (long nn=0; nn<dim_node; ++nn)
          {

            //printf("\n\teig_Idx = %i", pildofs[nn]*num_eig+eigIdx);fflush(stdout);
            //printf("\n\t\teig_Vec[%i] = %f", pildofs[nn]*num_eig+eigIdx, eig_Vec[pildofs[nn]*num_eig+eigIdx]);fflush(stdout);

            pupil_kernel[ii] += jSfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*std::exp(-ZJ*dot(rFld,rSrc))*wtSrc;
          }

        }
      }
    }

    for (long ii=0; ii<npqa; ++ii) pupil_kernel[ii] /= (4.0*M_PI*M_PI);

    for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

      long rowIdx = pupil_faces[pupilRowIdx];

      for (long j=0; j<dim_node; ++j) rowdofs[j] = dof_nodes_pupil[faces_pupil[rowIdx].vertices[j]].dofIdx;

      jj_mat = std::complex<double>(0.0,0.0);

      for (long ii=0; ii<npqa; ++ii) {

        splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
        tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil,jacFld);
        wtFld = pqa.data(ii,3)*0.5*jacFld;
        node_func_point(splxFld, dim_node, jFfun);

        for (long jj=0; jj<npqa; ++jj) {

          splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
          tri_trans(splxSrc.data(),rSrc,faces_mask[colIdx],nodes_mask.data(),jacSrc);
          wtSrc = pqa.data(jj,3)*0.5*jacSrc;
          node_func_point(splxSrc, dim_node, jSfun);

          kernel = pupil_kernel[jj] * std::exp(ZJ*dot(rSrc,rFld));

          for (long mm=0; mm<dim_node; ++mm)
            for (long nn=0; nn<dim_node; ++nn)
              jj_mat(mm,nn) += jFfun[mm]*jSfun[nn]*kernel*wtFld*wtSrc;
        }
      }

      //printf("\npupilRowIdx = %i ", pupilRowIdx);fflush(stdout);
      push_data_nonsymm(dof_tot_mask,dim_node,dim_node,rowdofs.data(),coldofs.data(),jj_mat.data(),mat_mask);
      //printf("\tdone.");fflush(stdout);

    }

  }

  #pragma omp parallel for default(none) shared(std::cout,stdout,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

    long threadID = omp_get_thread_num();

    long rowIdx = pupil_faces[pupilRowIdx];

    std::vector<std::complex<double> >  j_vec;
    nym::Vector<double,3> splxFld;  // simplex coordinate
    double                wtFld;    // weights
    nym::Vector<double,3> rFld;     // position vector
    std::vector<double>   jFfun;    // testing and basis functions
    double                jacFld;   // Jacobian
    std::vector<long>     rowdofs(dim_node);

    for (long j=0; j<dim_node; ++j) rowdofs[j] = dof_nodes_pupil[faces_pupil[rowIdx].vertices[j]].dofIdx;

    j_vec.assign(dim_node,std::complex<double>(0.0,0.0));

    for (long ii=0; ii<npqa; ++ii) {

      splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
      tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil,jacFld);
      wtFld = pqa.data(ii,3)*0.5*jacFld;
      node_func_point(splxFld, dim_node, jFfun);

      for (long mm=0; mm<dim_node; ++mm)
        for (long nn=0; nn<dim_node; ++nn)
          j_vec[mm] += std::complex<double>(jFfun[mm]*jFfun[nn]*eig_Vec[rowdofs[nn]*num_eig+eigIdx]*wtFld,0.0);

    }

    push_data_(dim_node,rowdofs.data(),j_vec.data(),rhs_mask);

  }

  printf("\n\ntime for assembly: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}


void mask::Mask_LS_Solve(std::string pupilDirName, long eIdxIpt)
{
  //printf("\nstart least square solution...\n");fflush(stdout);

  double t1 = omp_get_wtime();

  if (param->mask_opt_bounded == 0)
  {
    if      (mask_dim == 0) // 1.5-D mask problem in k
    {
      double *mat_temp; mat_temp = new double[matSize_mask];
      double *vec_temp; vec_temp = new double[dof_tot_pupil];
      for (long ii = 0; ii < matSize_mask;  ++ ii) mat_temp[ii] = mat_mask_1Dk[ii];
      for (long ii = 0; ii < dof_tot_pupil; ++ ii) vec_temp[ii] = rhs_mask_1Dk[ii];

      printf("\nstart least square solution...\n");fflush(stdout);

      t1 = omp_get_wtime();
      double rcond = std::pow(10,-ls_rcond);
      printf("\n\n=============================================\n");fflush(stdout);
      printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);

      long   rank = ls.d_least_square(ls_method, rcond, dof_tot_pupil, dof_tot_mask, (double *)mat_temp, (double *)vec_temp);
      double resd = ls.d_residual(dof_tot_pupil, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk, vec_temp);
 
      if ( dof_tot_pupil >= dof_tot_mask )
        for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
      else {
        for (long ii = 0;             ii < dof_tot_pupil; ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
        for (long ii = dof_tot_pupil; ii < dof_tot_mask;  ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = 0.0;
      }

      Write_1D_k(pupilDirName, 0, rank, resd);

      delete [] mat_temp;
      delete [] vec_temp;

      printf("\n\nLeast square problem solved.\n" );fflush(stdout);
      printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
      /*
      {
        double *mat_temp; mat_temp = new double[matSize_mask];
        double *vec_temp; vec_temp = new double[dof_tot_pupil];
 
        delete [] sln_mask_1Dk;
        ld_mask = 16;
        sln_mask_1Dk = new double[dof_tot_mask*ld_mask];
 
        std::vector<long>   rank; rank.resize(ld_mask);
        std::vector<double> resd; resd.resize(ld_mask);
 
        for (int idx = 1; idx <= ld_mask; ++idx) {
 
          for (long ii = 0; ii < matSize_mask;  ++ ii) mat_temp[ii] = mat_mask_1Dk[ii];
          for (long ii = 0; ii < dof_tot_pupil; ++ ii) vec_temp[ii] = rhs_mask_1Dk[ii];
 
          printf("\nstart least square solution...\n");fflush(stdout);
 
          t1 = omp_get_wtime();
 
          double rcond = std::pow(10,-idx);
          printf("\n\n=============================================\n");fflush(stdout);
          printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);
 
          lapack_solver ls;
          rank[idx-1] = ls.d_least_square(ls_method, rcond, dof_tot_pupil, dof_tot_mask, (double *)mat_temp, (double *)vec_temp);
          resd[idx-1] = ls.d_residual(dof_tot_pupil, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk, vec_temp);
 
          if (dof_tot_pupil>=dof_tot_mask)
            for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dk[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
          else {
            for (long ii = 0;             ii < dof_tot_pupil; ++ii) sln_mask_1Dk[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
            for (long ii = dof_tot_pupil; ii < dof_tot_mask;  ++ii) sln_mask_1Dk[(idx-1)*dof_tot_mask+ii] = 0.0;
          }
 
          printf("\n\nLeast square problem solved.\n" );fflush(stdout);
          printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
        }
 
        Write_1D_k_all(pupilDirName, ld_mask, rank.data(), resd.data());
 
        delete [] mat_temp;
        delete [] vec_temp;
      }
      */
    }
    else if (mask_dim == 1) // 1.5-D mask problem in phi
    {
      std::complex<double> *mat_temp; mat_temp = new std::complex<double>[matSize_mask];
      std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_pupil];
      for (long ii = 0; ii < matSize_mask;  ++ ii) mat_temp[ii] = mat_mask_1Dphi[ii];
      for (long ii = 0; ii < dof_tot_pupil; ++ ii) vec_temp[ii] = rhs_mask_1Dphi[ii];

      printf("\n\n=============================================\n");fflush(stdout);
      printf("\nstart least square solution...\n");fflush(stdout);
 
      t1 = omp_get_wtime();
 
      double rcond = std::pow(10,-ls_rcond);
      printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);

      long rank = ls.z_least_square(ls_method, rcond, dof_tot_pupil, dof_tot_mask, (std::complex<double> *)mat_temp, (std::complex<double> *)vec_temp);
 
      double res = 0.0;
      if (dof_tot_pupil>=dof_tot_mask) {
        for (long ii = 0;            ii < dof_tot_mask;   ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
        for (long ii = dof_tot_mask; ii < dof_tot_pupil;  ++ii) { res += std::norm(vec_temp[ii]); vec_temp[ii] = 0.0; }
      }
      else {
        for (long ii = 0;             ii < dof_tot_pupil; ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
        for (long ii = dof_tot_pupil; ii < dof_tot_mask;  ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = 0.0;
      }
 
      double resd = ls.z_residual(dof_tot_pupil, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_mask_1Dphi);

      Write_1D_phi(pupilDirName, 0, rank, resd);
 
      delete [] mat_temp;
      delete [] vec_temp;
 
      printf("\n\nLeast square residual is %g.\n", res);fflush(stdout);
      printf("\n\nLeast square problem solved.\n" );fflush(stdout);
      printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
      /* 
      {
        std::complex<double> *mat_temp; mat_temp = new std::complex<double>[matSize_mask];
        std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_pupil];
 
        delete [] sln_mask_1Dphi;
        ld_mask = 16;
        sln_mask_1Dphi = new std::complex<double>[dof_tot_mask*ld_mask];
 
        std::vector<long>   rank; rank.resize(ld_mask);
        std::vector<double> resd; resd.resize(ld_mask);
 
        for (int idx = 1; idx <= ld_mask; ++idx) {
 
          for (long ii = 0; ii < matSize_mask;  ++ ii) mat_temp[ii] = mat_mask_1Dphi[ii];
          for (long ii = 0; ii < dof_tot_pupil; ++ ii) vec_temp[ii] = rhs_mask_1Dphi[ii];
 
          printf("\n\n=============================================\n");fflush(stdout);
          printf("\nstart least square solution...\n");fflush(stdout);
 
          t1 = omp_get_wtime();
 
          double rcond = std::pow(10,-idx); //if (idx == 0) rcond =0.99;
          printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);
 
          lapack_solver ls;
          rank[idx-1] = ls.z_least_square(ls_method, rcond, dof_tot_pupil, dof_tot_mask, (std::complex<double> *)mat_temp, (std::complex<double> *)vec_temp);
 
          double res = 0.0;
          if (dof_tot_pupil>=dof_tot_mask) {
            for (long ii = 0;            ii < dof_tot_mask;   ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
            for (long ii = dof_tot_mask; ii < dof_tot_pupil;  ++ii) { res += std::norm(vec_temp[ii]); vec_temp[ii] = 0.0; }
          }
          else {
            for (long ii = 0;             ii < dof_tot_pupil; ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
            for (long ii = dof_tot_pupil; ii < dof_tot_mask;  ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = 0.0;
          }
 
          resd[idx-1] = ls.z_residual(dof_tot_pupil, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, vec_temp);
 
          printf("\n\nLeast square residual is %g.\n", res);fflush(stdout);
          printf("\n\nLeast square problem solved.\n" );fflush(stdout);
          printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
        }
 
        Write_1D_phi_all(pupilDirName, ld_mask, rank.data(), resd.data());
 
        delete [] mat_temp;
        delete [] vec_temp;
      }
      */
    }
    else if (mask_dim == 2) // 2-D mask problem
    {
      ls.z_least_square(ls_method, std::pow(10,-ls_rcond), dof_tot_pupil, dof_tot_mask, (std::complex<double> *)mat_mask, (std::complex<double> *)rhs_mask);
      //ls.norm_solve(dof_tot_pupil, dof_tot_mask, (std::complex<double> *)mat_mask, (std::complex<double> *)rhs_mask);
 
      if (dof_tot_pupil>=dof_tot_mask)
        for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask[ii] = rhs_mask[ii];
      else {
        for (long ii = 0;             ii < dof_tot_pupil; ++ii) sln_mask[ii] = rhs_mask[ii];
        for (long ii = dof_tot_pupil; ii < dof_tot_mask;  ++ii) sln_mask[ii] = ZZERO;
      }
    }
  }

  else
  {
    if      (mask_dim == 0) // 1.5-D mask problem in k
    {
      double *mat_temp; mat_temp = new double[matSize_mask];
      double *vec_temp; vec_temp = new double[dof_tot_pupil];
      //double *mat_tem2; mat_tem2 = new double[matSize_mask];
      double *vec_tem2; vec_tem2 = new double[dof_tot_pupil];
      double *sln_bond; sln_bond = new double[2*dof_tot_mask];
      double *w;               w = new double[dof_tot_mask];
      long   *index;       index = new long[dof_tot_mask];
      double  rnorm;
      long    nsetp, ierr;
 
      delete [] sln_mask_1Dk;
      sln_mask_1Dk = new double[dof_tot_mask];

      printf("\n==========================================================\n");fflush(stdout);
      printf("\nResidual calculated using a flat-top FPM: \n");fflush(stdout);
      for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
        sln_mask_1Dk[jj] = 1.0;
      }

      lapack_solver ls;
      ls.d_residual(dof_tot_pupil, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk, sln_mask_1Dk);
      printf("\n\n==========================================================\n");fflush(stdout);
 
      // a
      for (long ii = 0; ii < dof_tot_pupil;  ++ ii) {
        for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
          mat_temp[jj*dof_tot_pupil+ii] = mat_mask_1Dk[ii*dof_tot_mask+jj]; // row-major to col-major
          //mat_tem2[jj*dof_tot_pupil+ii] = mat_mask_1Dk[ii*dof_tot_mask+jj]; // row-major to col-major
        }
      }
      // b
      for (long ii = 0; ii < dof_tot_pupil; ++ ii) {
        vec_temp[ii] = rhs_mask_1Dk[ii];
        vec_tem2[ii] = rhs_mask_1Dk[ii];
      }
      // x
      for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
        sln_bond[jj*2  ] = lower_bond;
        sln_bond[jj*2+1] = upper_bond;
        sln_mask_1Dk[jj] = 0.5; // initial value
      }
 
      printf("\nstart Bounded-Variable Least-Squares (BVLS) solution...\n");fflush(stdout);
 
      t1 = omp_get_wtime();
 
      bvls_(&dof_tot_pupil, &dof_tot_mask, mat_temp, vec_temp, sln_bond, sln_mask_1Dk, &rnorm, &nsetp, w, index, &ierr);
      //bvls_report_(&dof_tot_pupil, &dof_tot_mask, mat_tem2, vec_tem2, sln_bond, sln_mask_1Dk, &rnorm, &nsetp, w, index, &ierr);
      printf("\n==========================================================\n");fflush(stdout);
      bvls_summary_(&dof_tot_pupil, vec_tem2, &rnorm, &nsetp, &ierr);
      printf("\n==========================================================");fflush(stdout);
 
      printf("\n\nLeast square problem solved.\n" );fflush(stdout);
      printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
      Write_1D_k(pupilDirName, 0, 0, 0);
 
      delete [] mat_temp;
      delete [] vec_temp;
      //delete [] mat_tem2;
      delete [] vec_tem2;
      delete [] sln_bond;
      delete [] w;
      delete [] index;
    }
    else if (mask_dim == 1) // 1.5-D mask problem in phi
    {
        std::complex<double> *mat_temp; mat_temp = new std::complex<double>[matSize_mask];
        std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_pupil];
 
        delete [] sln_mask_1Dphi;
        ld_mask = 16;
        sln_mask_1Dphi = new std::complex<double>[dof_tot_mask*ld_mask];
 
        std::vector<long>   rank; rank.resize(ld_mask);
        std::vector<double> resd; resd.resize(ld_mask);
 
        for (int idx = 1; idx <= ld_mask; ++idx) {
 
          for (long ii = 0; ii < matSize_mask;  ++ ii) mat_temp[ii] = mat_mask_1Dphi[ii];
          for (long ii = 0; ii < dof_tot_pupil; ++ ii) vec_temp[ii] = rhs_mask_1Dphi[ii];
 
          printf("\n\n=============================================\n");fflush(stdout);
          printf("\nstart least square solution...\n");fflush(stdout);
 
          t1 = omp_get_wtime();
 
          double rcond = std::pow(10,-idx); //if (idx == 0) rcond =0.99;
          printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);
 
          lapack_solver ls;
          rank[idx-1] = ls.z_least_square(ls_method, rcond, dof_tot_pupil, dof_tot_mask, (std::complex<double> *)mat_temp, (std::complex<double> *)vec_temp);
 
          double res = 0.0;
          if (dof_tot_pupil>=dof_tot_mask) {
            for (long ii = 0;            ii < dof_tot_mask;   ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
            for (long ii = dof_tot_mask; ii < dof_tot_pupil;  ++ii) { res += std::norm(vec_temp[ii]); vec_temp[ii] = 0.0; }
          }
          else {
            for (long ii = 0;             ii < dof_tot_pupil; ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
            for (long ii = dof_tot_pupil; ii < dof_tot_mask;  ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = 0.0;
          }
 
          resd[idx-1] = ls.z_residual(dof_tot_pupil, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, vec_temp);
 
          printf("\n\nLeast square residual is %g.\n", res);fflush(stdout);
          printf("\n\nLeast square problem solved.\n" );fflush(stdout);
          printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
        }
 
        Write_1D_phi_all(pupilDirName, ld_mask, rank.data(), resd.data());
 
        delete [] mat_temp;
        delete [] vec_temp;
    }
    else if (mask_dim == 2) // 2-D mask problem
    {
      ls.z_least_square(ls_method, std::pow(10,-ls_rcond), dof_tot_pupil, dof_tot_mask, (std::complex<double> *)mat_mask, (std::complex<double> *)rhs_mask);
      //ls.norm_solve(dof_tot_pupil, dof_tot_mask, (std::complex<double> *)mat_mask, (std::complex<double> *)rhs_mask);
 
      if (dof_tot_pupil>=dof_tot_mask)
        for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask[ii] = rhs_mask[ii];
      else {
        for (long ii = 0;             ii < dof_tot_pupil; ++ii) sln_mask[ii] = rhs_mask[ii];
        for (long ii = dof_tot_pupil; ii < dof_tot_mask;  ++ii) sln_mask[ii] = ZZERO;
      }
    }
  }

  //printf("\n\nLeast square problem solved.\n" );fflush(stdout);
  //printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Mask_GN_Solve()
{}
/*
{
  double t1 = omp_get_wtime();

  printf("\nstart Gauss-Newton solution...\n");fflush(stdout);

  gn.Initialize(dof_tot_pupil, dof_tot_mask);
  gn.Prepare((std::complex<double> *)mat_mask, (std::complex<double> *)rhs_mask);

  gn.Gauss_Newton(0, (std::complex<double> *)sln_mask);

  printf("\n\nGauss-Newton solution completed.\n" );fflush(stdout);
  printf("\ntime for Gauss-Newton solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}
*/

void mask::Write_1D_k_all(std::string pupilDirName, long idxCnt, long * rank, double * resd)
{
  printf("\nstart mask export...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::string fileName = pupilDirName + "/Mask_rho_all.m";

  ofstream outputFile(fileName.c_str());

  outputFile << "% k\t";        for (long ii = 0; ii < idxCnt; ++ ii) outputFile << "Mask_" << ii+1 << "\t"; outputFile << std::endl;
  outputFile << "% rank\t";     for (long ii = 0; ii < idxCnt; ++ ii) outputFile << rank[ii] << "\t";        outputFile << std::endl;
  outputFile << "% residual\t"; for (long ii = 0; ii < idxCnt; ++ ii) outputFile << resd[ii] << "\t";        outputFile << std::endl;

  outputFile << "rho = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    outputFile << mask_seg_len * ii << "\t";
  }
  outputFile << "\n];" << std::endl;

  outputFile << "Mask = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    for (long idx = 0; idx < idxCnt; ++ idx) {
      outputFile << sln_mask_1Dk[idx*dof_tot_mask+ii] << "\t";
    }
    outputFile << std::endl;
  }
  outputFile << "];" << std::endl;

  outputFile.close();

  printf("\nmask function exported.\n");fflush(stdout);
  printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Write_1D_phi_all(std::string pupilDirName, long idxCnt, long * rank, double * resd)
{
  printf("\nstart mask export...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::string fileName = pupilDirName + "/Mask_phi_all.m";

  ofstream outputFile(fileName.c_str());

  outputFile << "% phi\t";      for (long ii = 0; ii < idxCnt; ++ ii) outputFile << "Mask_" << ii+1 << "\t"; outputFile << std::endl;
  outputFile << "% rank\t";     for (long ii = 0; ii < idxCnt; ++ ii) outputFile << rank[ii] << "\t";        outputFile << std::endl;
  outputFile << "% residual\t"; for (long ii = 0; ii < idxCnt; ++ ii) outputFile << resd[ii] << "\t";        outputFile << std::endl;

  outputFile << "phi = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    outputFile << mask_seg_len * ii << "\t";
  }
  outputFile << "\n];" << std::endl;

  outputFile << "\nMask = [" << std::endl;
  double re, im;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    for (long idx = 0; idx < idxCnt; ++ idx) {
      re = std::real(sln_mask_1Dphi[idx*dof_tot_mask+ii]);
      im = std::imag(sln_mask_1Dphi[idx*dof_tot_mask+ii]); 
      if (im >= 0.0) outputFile << std::scientific << std::setprecision(17) << re << "+" << std::scientific << std::setprecision(17) << std::abs(im) << "i\t";
      else           outputFile << std::scientific << std::setprecision(17) << re << "-" << std::scientific << std::setprecision(17) << std::abs(im) << "i\t";
    }
    outputFile << std::endl;
  }
  outputFile << "];" << std::endl;

  outputFile.close();

  printf("\nmask function exported.\n");fflush(stdout);
  printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Write_1D_phi_charge(std::string pupilDirName, long charge_repeat, std::vector<std::vector<std::complex<double> > > &sln_array, double * resd)
{
  printf("\nstart mask export...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::string fileName = pupilDirName + "/Mask_phi_all_charge.m";

  ofstream outputFile(fileName.c_str());

  if (charge_repeat == 1) { //charge = param->mask_charge;
    outputFile << "% phi\tMask_" << param->mask_charge << "\t" << std::endl;
    outputFile << "% residual\t" << resd[0] << "\t" << std::endl;
  }
  else {                  //charge = idx+1;
    outputFile << "% phi\t";      for (long ii = 0; ii < charge_repeat; ++ ii) outputFile << "Mask_" << ii+1 << "\t"; outputFile << std::endl;
    outputFile << "% residual\t"; for (long ii = 0; ii < charge_repeat; ++ ii) outputFile << resd[ii] << "\t";        outputFile << std::endl;
  }


  outputFile << "\nphi = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    outputFile << mask_seg_len * ii << "\t";
  }
  outputFile << "\n];" << std::endl;

  for (long jj = 0; jj < charge_repeat; ++ jj) {

    long idx;
    if (charge_repeat == 1) idx = param->mask_charge;
    else                    idx = jj + 1;

    outputFile << "\nMask_" << idx << " = [" << std::endl;
    double re, im;
    for (long ii = 0; ii < dof_tot_mask; ++ ii) {
      re = std::real(sln_array[jj][ii]);
      im = std::imag(sln_array[jj][ii]); 
      if (im >= 0.0) outputFile << std::scientific << std::setprecision(17) << re << "+" << std::scientific << std::setprecision(17) << std::abs(im) << "i\t";
      else           outputFile << std::scientific << std::setprecision(17) << re << "-" << std::scientific << std::setprecision(17) << std::abs(im) << "i\t";
    }
    outputFile << "\n];" << std::endl;
  }

  outputFile.close();

  printf("\nmask function exported.\n");fflush(stdout);
  printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Write_1D_phi_charge(std::string pupilDirName, long charge_repeat, std::vector<std::vector<double> > &sln_array_amp, std::vector<std::vector<double> > &sln_array_pha, double * resd)
{
  printf("\nstart mask export...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::string fileName = pupilDirName + "/Mask_phi_all_charge.m";

  ofstream outputFile(fileName.c_str());

  if (charge_repeat == 1) { //charge = param->mask_charge;
    outputFile << "% phi\tMask_" << param->mask_charge << "\t" << std::endl;
    outputFile << "% residual\t" << resd[0] << "\t" << std::endl;
  }
  else {                  //charge = idx+1;
    outputFile << "% phi\t";      for (long ii = 0; ii < charge_repeat; ++ ii) outputFile << "Mask_" << ii+1 << "\t"; outputFile << std::endl;
    outputFile << "% residual\t"; for (long ii = 0; ii < charge_repeat; ++ ii) outputFile << resd[ii] << "\t";        outputFile << std::endl;
  }


  outputFile << "\nphi = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    outputFile << mask_seg_len * ii << "\t";
  }
  outputFile << "\n];" << std::endl;

  for (long jj = 0; jj < charge_repeat; ++ jj) {

    long idx;
    if (charge_repeat == 1) idx = param->mask_charge;
    else                    idx = jj + 1;

    outputFile << "\nMask_amp_" << idx << " = [" << std::endl;
    for (long ii = 0; ii < dof_tot_mask; ++ ii) {
      outputFile << std::scientific << std::setprecision(17) << sln_array_amp[jj][ii] << "\t";
    }
    outputFile << "\n];" << std::endl;

    outputFile << "\nMask_ang_" << idx << " = [" << std::endl;
    for (long ii = 0; ii < dof_tot_mask; ++ ii) {
      outputFile << std::scientific << std::setprecision(17) << sln_array_pha[jj][ii] << "\t";
    }
    outputFile << "\n];" << std::endl;
  }

  outputFile.close();

  printf("\nmask function exported.\n");fflush(stdout);
  printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Write_1D_k(std::string pupilDirName, long rcond, long rank, double resd)
{
  printf("\nstart mask export...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::stringstream j_ss;
  j_ss << rcond;
  std::string j_str(j_ss.str());
  std::string fileName = pupilDirName + "/Mask_rho_" + j_str + ".m";

  ofstream outputFile(fileName.c_str());

  outputFile << "% rank\t";     outputFile << rank << "\t";        outputFile << std::endl;
  outputFile << "% residual\t"; outputFile << resd << "\t";        outputFile << std::endl;
  outputFile << "% k\t";        for (long ii = 0; ii < num_eig; ++ ii) outputFile << "Pupil_" << ii+1 << "\t"; outputFile << std::endl;

  outputFile << "rho = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    outputFile << mask_seg_len * ii << "\t";
  }
  outputFile << "\n];" << std::endl;

  outputFile << "Mask = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    for (long idx = num_eig-1; idx >= 0; -- idx) {
      outputFile << sln_mask_1Dk[idx*dof_tot_mask+ii] << "\t";
    }
    outputFile << std::endl;
  }
  outputFile << "];" << std::endl;

  outputFile.close();

  printf("\nmask function exported.\n");fflush(stdout);
  printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Write_1D_k_complex(std::string pupilDirName, long rcond, long rank, double resd)
{
  printf("\nstart mask export...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::stringstream j_ss;
  j_ss << rcond;
  std::string j_str(j_ss.str());
  std::string fileName = pupilDirName + "/Mask_rho_" + j_str + ".m";

  ofstream outputFile(fileName.c_str());

  outputFile << "% rank\t";     outputFile << rank << "\t";        outputFile << std::endl;
  outputFile << "% residual\t"; outputFile << resd << "\t";        outputFile << std::endl;
  outputFile << "% k\t";        for (long ii = 0; ii < num_eig; ++ ii) outputFile << "Pupil_" << ii+1 << "\t"; outputFile << std::endl;

  outputFile << "rho = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    outputFile << mask_seg_len * ii << "\t";
  }
  outputFile << "\n];" << std::endl;

  outputFile << "Mask = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    for (long idx = num_eig-1; idx >= 0; -- idx) {
      outputFile << sln_mask_1Dk_c[idx*dof_tot_mask+ii] << "\t";
    }
    outputFile << std::endl;
  }
  outputFile << "];" << std::endl;

  outputFile.close();

  printf("\nmask function exported.\n");fflush(stdout);
  printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Write_1D_k_mat_vec(std::string pupilDirName, long row, long col, double *mat, double *vec)
{
  printf("\nstart mask problem export...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::string fileName = pupilDirName + "/Mask_rho_problem.m";

  ofstream outputFile(fileName.c_str());

  outputFile << "rho = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    outputFile << mask_seg_len * ii << "\t";
  }
  outputFile << "\n];" << std::endl;

  outputFile << "Mat_A = [" << std::endl;
  for (long ii = 0; ii < row; ++ ii) {
    for (long jj = 0; jj < col-1; ++ jj) {
      outputFile << std::scientific << std::setprecision(17) << mat[ii*col+jj] << ", ";
    }
    outputFile << std::scientific << std::setprecision(17) << mat[ii*col+col-1] << "\n";
  }
  outputFile << "];" << std::endl << std::endl;

  outputFile << "Vec_b = [" << std::endl;
  for (long ii = 0; ii < row; ++ ii) {
    outputFile << std::scientific << std::setprecision(17) << vec[ii] << "\n";
  }
  outputFile << "];" << std::endl << std::endl;

  outputFile.close();

  printf("\nmask problem exported.\n");fflush(stdout);
  printf("\ntime for mask problem export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Read_1D_k(std::string pupilDirName, long rcond)
{
  printf("\nstart mask import...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::stringstream j_ss;
  j_ss << rcond;
  std::string j_str(j_ss.str());
  std::string fileName = pupilDirName + "/Mask_rho_" + j_str + ".dat";

  ifstream inputFile(fileName.c_str());

  std::string strTmp;
  double      valTmp;

  inputFile >> strTmp; for (long ii = 0; ii < num_eig; ++ ii) inputFile >> strTmp;

  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    inputFile >> valTmp;
    //for (long idx = 0; idx < num_eig; ++ idx) {
    for (long idx = num_eig-1; idx >= 0; -- idx) {
      inputFile >> sln_mask_1Dk[idx*dof_tot_mask+ii];
    }
  }

  inputFile.close();

  printf("\nmask function imported.\n");fflush(stdout);
  printf("\ntime for mask function import: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Write_1D_phi(std::string pupilDirName, long rcond, long rank, double resd)
{
  printf("\nstart mask export...\n");fflush(stdout);
  double t1 = omp_get_wtime();

  std::stringstream j_ss;
  j_ss << rcond;
  std::string j_str(j_ss.str());
  std::string fileName = pupilDirName + "/Mask_phi_" + j_str + ".m";

  ofstream outputFile(fileName.c_str());

  outputFile << "% rank\t";     outputFile << rank << "\t";        outputFile << std::endl;
  outputFile << "% residual\t"; outputFile << resd << "\t";        outputFile << std::endl;
  outputFile << "% phi\t"; for (long ii = 0; ii < num_eig; ++ ii) outputFile << "Pupil_" << ii+1 << "\t"; outputFile << std::endl;

  outputFile << "phi = [" << std::endl;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    outputFile << mask_seg_len * ii << "\t";
  }
  outputFile << "\n];" << std::endl;

  outputFile << "Mask = [" << std::endl;
  double re, im;
  for (long ii = 0; ii < dof_tot_mask; ++ ii) {
    for (long idx = num_eig-1; idx >= 0; -- idx) {
      re = std::real(sln_mask_1Dphi[idx*dof_tot_mask+ii]);
      im = std::imag(sln_mask_1Dphi[idx*dof_tot_mask+ii]); 
      if (im >= 0.0) outputFile << re << "+" << std::abs(im) << "i\t";
      else           outputFile << re << "-" << std::abs(im) << "i\t";
    }
    outputFile << std::endl;
  }
  outputFile << "];" << std::endl;

  outputFile.close();

  printf("\nmask function exported.\n");fflush(stdout);
  printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::VTK_export(long plIdx)
{
  printf("\nstart mask export...\n");fflush(stdout);

  double t1 = omp_get_wtime();

  long triNum = faces_mask.size();
  long nodNum = nodes_mask.size();

  long expNum = 3; // Number of export quantities

  float ** fieldExp;
  fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) {
    fieldExp[ii] = new float [nodNum]; //scalar
    #pragma omp parallel for default(none) shared(ii, nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[ii][jj] = 0.0;
  }

  printf("\nexporting least square result: ");fflush(stdout);

  #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp) schedule(guided) num_threads(maxNumThreads)
  for (long inode = 0; inode < nodNum; ++ inode) {

    if (dof_nodes_mask[inode].dof) {
      long dof = dof_nodes_mask[inode].dofIdx;
      fieldExp[0][inode] = std::real(sln_mask[dof]);
      fieldExp[1][inode] = std::imag(sln_mask[dof]);
      fieldExp[2][inode] = std::abs (sln_mask[dof]);
    }
    else {
      long n0   = dof_nodes_mask[inode].vertices[0];
      long n1   = dof_nodes_mask[inode].vertices[1];
      long dof0 = dof_nodes_mask[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
      long dof1 = dof_nodes_mask[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
      std::complex<double> field = sln_mask[dof0]+sln_mask[dof1];
      fieldExp[0][inode] = 0.5*std::real(field);
      fieldExp[1][inode] = 0.5*std::imag(field);
      fieldExp[2][inode] = 0.5*std::abs (field);
    }

  }

  std::vector< const char* > export_names;
  std::vector< std::string > export_name_strings;
  export_names.resize(expNum);
  export_name_strings.resize(expNum);
  export_name_strings[0] = ("MaskFunction_real"); export_names[0] = export_name_strings[0].c_str();
  export_name_strings[1] = ("MaskFunction_imag"); export_names[1] = export_name_strings[1].c_str();
  export_name_strings[2] = ("MaskFunction_abs");  export_names[2] = export_name_strings[2].c_str();

  //std::stringstream f_ss;
  //f_ss << num_eig-eigIdx; // starts from 1
  //std::string f_str(f_ss.str());

  std::stringstream i_ss;
  i_ss << plIdx;
  std::string i_str(i_ss.str());

  std::string fileName = maskDirName + "/Mask_" + i_str;

  vtkOut.XMLDensityOutHighOrder(false, fileName.c_str(), 0.0, nodes_mask.data(), nodes_mask.size(),
                                faces_mask.data(), faces_mask.size(), export_names.data(), fieldExp, expNum);

  printf("\nmask function exported.\n");fflush(stdout);
  printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Scatter_Output(long triNum, long nodNum, std::vector<double> &eig_Val)
{
  printf("\nstart pupil incident and scattered fields export...\n");fflush(stdout);

  double t1 = omp_get_wtime();

  //long triNum = faces_pupil->size();
  //long nodNum = nodes_pupil->size();

  long expNum = 2; // Number of export quantities

  float ** fieldExp;
  fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) {
    fieldExp[ii] = new float [nodNum]; //scalar
    #pragma omp parallel for default(none) shared(ii, nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[ii][jj] = 0.0;
  }

  printf("\nexporting scatter result: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      if (nodes_pupil[inode].res_out) {

        if (nodes_pupil[inode].pupil) {
          if (dof_nodes_pupil[inode].dof) {
            long dof = dof_nodes_pupil[inode].dofIdx;
            fieldExp[0][inode] = eig_Vec[dof*num_eig+eigIdx];
          }
          else {
            long n0   = dof_nodes_pupil[inode].vertices[0];
            long n1   = dof_nodes_pupil[inode].vertices[1];
            long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
            long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
            fieldExp[0][inode] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
          }
        }

        else { // a node outside the pupil plane

          nym::Vector<double,3> splxSrc;   // simplex coordinate
          nym::Vector<double,3> rFld,rSrc; // field position vector
          std::vector<double>   jSfun;     // basis functions
          double                jacSrc;    // Jacobian
          double                wtSrc;     // weights
          double                eigenfunc; // eigen function
          double                kernel;    // kernel of integration
          long                  dof;

          eigenfunc = 0.0;
          rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

          for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

            long colIdx = pupil_faces[pupilRowIdx];

            for (long jj=0; jj<npqa; ++jj) {

              splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
              tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil,jacSrc);
              wtSrc = pqa.data(jj,3)*0.5*jacSrc;
              node_func_point(splxSrc, dim_node, jSfun);

              kernel = kernel_func(1,rFld,rSrc,K0);

              for (long nn=0; nn<dim_node; ++nn) {
                dof = dof_nodes_pupil[faces_pupil[colIdx].vertices[nn]].dofIdx;
                if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
                eigenfunc += jSfun[nn]*kernel*wtSrc*eig_Vec[dof*num_eig+eigIdx];
              }

            }

          }

          fieldExp[0][inode] = eigenfunc / eigValue;

        }

      }

      //else { // boundary nodes_pupil
      //  fieldExp[0][inode] = std::numeric_limits<double>::quiet_NaN();
      //}

    }

    printf("\n\n");fflush(stdout);

    long progressCnt = 0, progress = 0;
    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      #pragma omp critical
      {
        long pgs = long(progressCnt*100/nodNum);
        if (pgs == progress) {
          printf("%i%% ", progress);fflush(stdout);
          ++ progress;
        }
        ++progressCnt;
      }
     
      long threadID = omp_get_thread_num();
     
      nym::Vector<double,3> splxPil;       // simplex coordinate
      nym::Vector<double,2> splxSrc;                // simplex coordinate
      double                wtSrc, wtPil;    // weights
      nym::Vector<double,3> rFld,  rPil;            // field position vector
      double                rSrc;                   // source position (k)
      std::vector<double>   jSfun,  jPfun;  // testing and basis functions
      double                jacSrc, jacPil; // Jacobian
      std::vector<long>     pildofs(dim_node);
      long                  dof;

      double eigenfunc = 0.0;

      rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

      for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

        for (long jj=0; jj<nplb; ++jj) {

          splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
          lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
          wtSrc = plb.data(jj,1)*jacSrc;
          jSfun.resize(dim_node_1D);
          for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

          if      (mask_dim == 0) {
            // =============================================================
            // Calculate the Hankel transform of pupil
            double kernel = 0.0;
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
           
              long cIdx = pupil_faces[pIdx];
           
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
           
              for (long kk=0; kk<npqb; ++kk) {
           
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
           
                double pilFunc = kernel_func(0,rFld,rPil,rSrc);
           
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
            // =============================================================

            for (long nn=0; nn<dim_node_1D; ++nn) {
              dof =  maskColIdx + nn;
              if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
              eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dk[dof];
            }
          }

          else if (mask_dim == 1) {
            // =============================================================
            // Calculate the kernal of integration
            std::complex<double> kernel = 0.0;
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
           
              long cIdx = pupil_faces[pIdx];
           
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
           
              for (long kk=0; kk<npqb; ++kk) {
           
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
           
                std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);
           
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
            // =============================================================

            for (long nn=0; nn<dim_node_1D; ++nn) {
              dof = (maskColIdx + nn) % num_mask;
              if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
              eigenfunc += std::abs(jSfun[nn]*kernel*wtSrc*sln_mask_1Dphi[dof]);
            }
          }

          else if (mask_dim == 2) {
            printf("\n\nmask::Scatter_Output -- This code only works for 1D Mask.\n\n");fflush(stdout);exit(1);
          }

        }
      }

      fieldExp[1][inode] = eigenfunc;

    }

    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Incident"); export_names[0] = export_name_strings[0].c_str();
    export_name_strings[1] = ("Scatter");  export_names[1] = export_name_strings[1].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    //std::stringstream i_ss;
    //i_ss << iterCnt;
    //std::string i_str(i_ss.str());

    std::string fileName = maskDirName + "/MaskDesign_Scattered_" + f_str; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_pupil, nodNum,
                                  faces_pupil, triNum, export_names.data(), fieldExp, expNum);
  }

  printf("\n\neigen-values, incident, and scattered fields exported.\n");fflush(stdout);
  printf("\ntime for scatter export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void mask::Assemble_Solve_Output_1D_k(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val)
{
  printf("\nstart 1D_k mask matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  eigIdx = eIdxIpt;

  for (long ii = 0; ii < matSize_mask; ++ ii) mat_mask_1Dk[ii] = 0.0;
  for (long ii = 0; ii < dof_tot_lyot; ++ ii) rhs_mask_1Dk[ii] = 0.0;

  long progressCnt = 0, progress = 0;
  printf("Matrix Assembly:\n");fflush(stdout);

  #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long inode = 0; inode < nodNum; ++ inode) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/nodNum);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }
    
    long threadID = omp_get_thread_num();

    long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
    if (rowdof <  0) {printf("\n\nMask Design -- Lyot dof label error.\n\n");fflush(stdout);exit(1);}
    if (rowdof >= dof_tot_lyot) continue;
    
    std::vector<double>   jj_mat;

    nym::Vector<double,3> splxPil;         // simplex coordinate
    nym::Vector<double,2> splxSrc;         // simplex coordinate
    double                wtSrc, wtPil;    // weights
    nym::Vector<double,3> rFld,  rPil;     // field position vector
    double                rSrc;            // source position (k)
    std::vector<double>   jSfun,  jPfun;   // testing and basis functions
    double                jacSrc, jacPil;  // Jacobian
    std::vector<long>     coldofs(dim_node_1D), pildofs(dim_node);
    long                  dof;

    double eigenfunc = 0.0;

    rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

    for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

      jj_mat.assign(dim_node_1D,0.0);
      for (long jj=0; jj<dim_node_1D; ++jj) coldofs[jj] = maskColIdx + jj;

      for (long jj=0; jj<nplb; ++jj) {

        splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
        lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
        wtSrc = plb.data(jj,1)*jacSrc;
        jSfun.resize(dim_node_1D);
        for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

        // =============================================================
        // Calculate the Hankel transform of pupil
        double kernel = 0.0;
        if (param->pupil_opt == 1 && param->task_opt == 2) { // Circular Pupil
          double R = param->pupil_radius;
          double r = std::sqrt(rFld(0)*rFld(0)+rFld(1)*rFld(1)+rFld(2)*rFld(2));
          kernel = kernel_func(rSrc, r, R);
        }
        else { // Pupil in general shape
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
              long cIdx = pupil_faces[pIdx];
            
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
            
              for (long kk=0; kk<npqb; ++kk) {
            
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
            
                double pilFunc = kernel_func(0,rFld,rPil,rSrc);
            
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
        }
        // =============================================================

        for (long nn=0; nn<dim_node_1D; ++nn)
          jj_mat[nn] += jSfun[nn]*kernel*wtSrc;
      }

      for (long nn=0; nn<dim_node_1D; ++nn) {
        long coldof = coldofs[nn];
        if (coldof == -1) continue;
        mat_mask_1Dk[rowdof*dof_tot_mask+coldof] += jj_mat[nn];
      }
    }

    if (nodes_pupil[inode].pupil) {
      if (dof_nodes_pupil[inode].dof) {
        long dof = dof_nodes_pupil[inode].dofIdx;
        rhs_mask_1Dk[rowdof] = eig_Vec[dof*num_eig+eigIdx];
      }
      else {
        long n0   = dof_nodes_pupil[inode].vertices[0];
        long n1   = dof_nodes_pupil[inode].vertices[1];
        long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
        long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
        rhs_mask_1Dk[rowdof] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
      }
    }

  }

  //Write_1D_k_mat_vec(pupilDirName, dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk);

  // =========================================
  t1 = omp_get_wtime();

  if (param->mask_opt_bounded == 0)
  {
    double *mat_temp; mat_temp = new double[matSize_mask];
    double *vec_temp; vec_temp = new double[dof_tot_lyot];
    for (long ii = 0; ii < matSize_mask; ++ ii) mat_temp[ii] = mat_mask_1Dk[ii];
    for (long ii = 0; ii < dof_tot_lyot; ++ ii) vec_temp[ii] = rhs_mask_1Dk[ii];

    printf("\nstart least square solution...\n");fflush(stdout);

    t1 = omp_get_wtime();
    double rcond = std::pow(10,-ls_rcond);
    printf("\n\n=============================================\n");fflush(stdout);
    printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);

    long   rank = ls.d_least_square(ls_method, rcond, dof_tot_lyot, dof_tot_mask, (double *)mat_temp, (double *)vec_temp);
    double resd = ls.d_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk, vec_temp);
 
    if ( dof_tot_lyot >= dof_tot_mask )
      for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
    else {
      for (long ii = 0;            ii < dof_tot_lyot; ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
      for (long ii = dof_tot_lyot; ii < dof_tot_mask; ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = 0.0;
    }

    Write_1D_k(pupilDirName, 0, rank, resd);

    delete [] mat_temp;
    delete [] vec_temp;

    printf("\n\nLeast square problem solved.\n" );fflush(stdout);
    printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
  }

  else
  {
    double *mat_temp; mat_temp = new double[matSize_mask];
    double *vec_temp; vec_temp = new double[dof_tot_lyot];
    //double *mat_tem2; mat_tem2 = new double[matSize_mask];
    double *vec_tem2; vec_tem2 = new double[dof_tot_lyot];
    double *sln_bond; sln_bond = new double[2*dof_tot_mask];
    double *w;               w = new double[dof_tot_mask];
    long   *index;       index = new long[dof_tot_mask];
    double  rnorm;
    long    nsetp, ierr;
 
    delete [] sln_mask_1Dk;
    sln_mask_1Dk = new double[dof_tot_mask];

    printf("\n==========================================================\n");fflush(stdout);
    printf("\nResidual calculated using a flat-top FPM: \n");fflush(stdout);
    for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
      sln_mask_1Dk[jj] = 1.0;
    }

    lapack_solver ls;
    ls.d_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk, sln_mask_1Dk);
    printf("\n\n==========================================================\n");fflush(stdout);
 
    // a
    for (long ii = 0; ii < dof_tot_lyot;  ++ ii) {
      for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
        mat_temp[jj*dof_tot_lyot+ii] = mat_mask_1Dk[ii*dof_tot_mask+jj]; // row-major to col-major
        //mat_tem2[jj*dof_tot_lyot+ii] = mat_mask_1Dk[ii*dof_tot_mask+jj]; // row-major to col-major
      }
    }
    // b
    for (long ii = 0; ii < dof_tot_lyot; ++ ii) {
      vec_temp[ii] = rhs_mask_1Dk[ii];
      vec_tem2[ii] = rhs_mask_1Dk[ii];
    }
    // x
    for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
      sln_bond[jj*2  ] = lower_bond;
      sln_bond[jj*2+1] = upper_bond;
      sln_mask_1Dk[jj] = 0.5; // initial value
    }
 
    printf("\nstart Bounded-Variable Least-Squares (BVLS) solution...\n");fflush(stdout);
 
    t1 = omp_get_wtime();
 
    bvls_(&dof_tot_lyot, &dof_tot_mask, mat_temp, vec_temp, sln_bond, sln_mask_1Dk, &rnorm, &nsetp, w, index, &ierr);
    ls.d_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk, sln_mask_1Dk);
    //bvls_report_(&dof_tot_lyot, &dof_tot_mask, mat_tem2, vec_tem2, sln_bond, sln_mask_1Dk, &rnorm, &nsetp, w, index, &ierr);
    printf("\n==========================================================\n");fflush(stdout);
    bvls_summary_(&dof_tot_lyot, vec_tem2, &rnorm, &nsetp, &ierr);
    printf("\n==========================================================");fflush(stdout);
 
    printf("\n\nLeast square problem solved.\n" );fflush(stdout);
    printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
    Write_1D_k(pupilDirName, 0, 0, 0);
 
    delete [] mat_temp;
    delete [] vec_temp;
    //delete [] mat_tem2;
    delete [] vec_tem2;
    delete [] sln_bond;
    delete [] w;
    delete [] index;
    
  }


  // =========================================
  printf("\nstart pupil incident and scattered fields export...\n");fflush(stdout);

  t1 = omp_get_wtime();

  long expNum = 2; // Number of export quantities

  float ** fieldExp;
  fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) {
    fieldExp[ii] = new float [nodNum]; //scalar
    #pragma omp parallel for default(none) shared(ii, nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[ii][jj] = 0.0;
  }

  printf("\nexporting scatter result: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      if (nodes_pupil[inode].res_out) {

        if (nodes_pupil[inode].pupil) {
          if (dof_nodes_pupil[inode].dof) {
            long dof = dof_nodes_pupil[inode].dofIdx;
            fieldExp[0][inode] = eig_Vec[dof*num_eig+eigIdx];
          }
          else {
            long n0   = dof_nodes_pupil[inode].vertices[0];
            long n1   = dof_nodes_pupil[inode].vertices[1];
            long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
            long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
            fieldExp[0][inode] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
          }
        }

        else { // a node outside the pupil plane

          nym::Vector<double,3> splxSrc;   // simplex coordinate
          nym::Vector<double,3> rFld,rSrc; // field position vector
          std::vector<double>   jSfun;     // basis functions
          double                jacSrc;    // Jacobian
          double                wtSrc;     // weights
          double                eigenfunc; // eigen function
          double                kernel;    // kernel of integration
          long                  dof;

          eigenfunc = 0.0;
          rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

          for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

            long colIdx = pupil_faces[pupilRowIdx];

            for (long jj=0; jj<npqa; ++jj) {

              splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
              tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil,jacSrc);
              wtSrc = pqa.data(jj,3)*0.5*jacSrc;
              node_func_point(splxSrc, dim_node, jSfun);

              kernel = kernel_func(1,rFld,rSrc,K0);

              for (long nn=0; nn<dim_node; ++nn) {
                dof = dof_nodes_pupil[faces_pupil[colIdx].vertices[nn]].dofIdx;
                if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
                eigenfunc += jSfun[nn]*kernel*wtSrc*eig_Vec[dof*num_eig+eigIdx];
              }

            }

          }

          fieldExp[0][inode] = eigenfunc / eigValue;

        }

      }

      //else { // boundary nodes_pupil
      //  fieldExp[0][inode] = std::numeric_limits<double>::quiet_NaN();
      //}

    }

    // == Calculate Scatter ==

    double *vec_temp; vec_temp = new double[dof_tot_lyot];

    CBLAS_TRANSPOSE transa = CblasNoTrans;
    double alpha = 1.0, beta  = 0.0;
    // y := alpha*A*x + beta*y
    cblas_dgemv ( CblasRowMajor, transa, dof_tot_lyot, dof_tot_mask, alpha, mat_mask_1Dk, dof_tot_mask, sln_mask_1Dk, 1, beta, vec_temp, 1);

    for (long inode = 0; inode < nodNum; ++ inode) {
      long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
      if (rowdof >= dof_tot_lyot) continue;
      fieldExp[1][inode] = vec_temp[rowdof];
    }

    delete [] vec_temp;

    progressCnt = 0; progress = 0;
    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      #pragma omp critical
      {
        long pgs = long(progressCnt*100/nodNum);
        if (pgs == progress) {
          printf("%i%% ", progress);fflush(stdout);
          ++ progress;
        }
        ++progressCnt;
      }

      long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
      if (rowdof < dof_tot_lyot) continue;
     
      long threadID = omp_get_thread_num();
     
      nym::Vector<double,3> splxPil;       // simplex coordinate
      nym::Vector<double,2> splxSrc;                // simplex coordinate
      double                wtSrc, wtPil;    // weights
      nym::Vector<double,3> rFld,  rPil;            // field position vector
      double                rSrc;                   // source position (k)
      std::vector<double>   jSfun,  jPfun;  // testing and basis functions
      double                jacSrc, jacPil; // Jacobian
      std::vector<long>     pildofs(dim_node);
      long                  dof;

      double eigenfunc = 0.0;

      rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

      for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

        for (long jj=0; jj<nplb; ++jj) {

          splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
          lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
          wtSrc = plb.data(jj,1)*jacSrc;
          jSfun.resize(dim_node_1D);
          for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

          // =============================================================
          // Calculate the Hankel transform of pupil
          double kernel = 0.0;
          if (param->pupil_opt == 1 && param->task_opt == 2) { // Circular Pupil
            double R = param->pupil_radius;
            double r = std::sqrt(rFld(0)*rFld(0)+rFld(1)*rFld(1)+rFld(2)*rFld(2));
            kernel = kernel_func(rSrc, r, R);
          }
          else { // Pupil in general shape
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
              long cIdx = pupil_faces[pIdx];
            
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
            
              for (long kk=0; kk<npqb; ++kk) {
            
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
            
                double pilFunc = kernel_func(0,rFld,rPil,rSrc);
            
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
          }
          // =============================================================

          for (long nn=0; nn<dim_node_1D; ++nn) {
            dof =  maskColIdx + nn;
            if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
            eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dk[dof];
          }
        }
      }

      fieldExp[1][inode] = eigenfunc;

    }


    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Incident"); export_names[0] = export_name_strings[0].c_str();
    export_name_strings[1] = ("Scatter");  export_names[1] = export_name_strings[1].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    //std::stringstream i_ss;
    //i_ss << iterCnt;
    //std::string i_str(i_ss.str());

    std::string fileName = maskDirName + "/MaskDesign_k_Scattered_" + f_str; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_pupil, nodNum,
                                  faces_pupil, triNum, export_names.data(), fieldExp, expNum);
  }

  printf("\n\neigen-values, incident, and scattered fields exported.\n");fflush(stdout);
  printf("\ntime for scatter export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

static void mask1Dk_func_jac(const real_1d_array &x, real_1d_array &fi, real_2d_array &jac, void *ptr)
{
    //
    //
    fi[0] = 0;
   // jac.setlength((s_dof_tot_mask*3)+1,s_dof_tot_mask*2);

    //cout << mask::mat_mask_1Dk_c[0] << endl;
    // cout << "A[0][0] " << s_A_real_matrix[0][0] << endl;

    // std::string test;
    //  cin >> test;
    

     // all entries of jacobian should be 0 unless explicitly set
     for(int jj= 0; jj < (s_dof_tot_mask*3)+1; ++jj)
     {   
        for(int kk= 0; kk < s_dof_tot_mask*2; ++kk) 
            {jac[jj][kk] = 0.0; 
                //printf("jac[jj][kk]  %f\n", jac[jj][kk] ); fflush(stdout);
            }
     }

    //  cout << "1" <<jac[0][0] << endl;
    //  cin >> test;

    for(int jj= 0; jj < s_dof_tot_lyot; ++jj)
    {   double p_rr=0.0,p_ii=0.0, p_ri=0.0,p_ir=0.0,c_r=0.0, c_i=0.0;
        // printf("p_rr %f,p_ii %f, p_ri %f,p_ir %f,c_r %f, c_i %f \n", p_rr,p_ii, p_ri,p_ir,c_r, c_i); fflush(stdout);

        // cout << "2" <<jac[0][0] << endl;
        for(int kk= 0; kk < s_dof_tot_mask; ++kk)
        {   //cout << "A[0][0] " << s_A_real_matrix[0][0] << endl;
            
            p_rr += s_A_real_matrix[jj][kk] * x[kk];
            p_ii += s_A_imag_matrix[jj][kk] * x[kk+s_dof_tot_mask];
            p_ri += s_A_real_matrix[jj][kk] * x[kk+s_dof_tot_mask];
            p_ir += s_A_imag_matrix[jj][kk] * x[kk];
            // cout << "A[0][0] " << s_A_real_matrix[0][0] << endl;
            // cin >> test;
            // printf("s_A_real_matrix[jj][kk] %f,x[kk] %f\n", s_A_real_matrix[jj][kk],x[kk]); fflush(stdout);
            // printf("p_rr %f,p_ii %f, p_ri %f,p_ir %f\n", p_rr,p_ii, p_ri,p_ir); fflush(stdout);

        }
        // cout << "A matrix ptr" << &s_A_real_matrix << endl;
        // cout <<"3" << jac[0][0] << endl;
        c_r = -s_b_real_matrix[jj] + p_rr - p_ii;
      
        c_i = -s_b_imag_matrix[jj] + p_ir + p_ri;

        // printf("p_rr %f,p_ii %f, p_ri %f,p_ir %f,c_r %f, c_i %f s_b_imag_matrix[jj] %f\n", p_rr,p_ii, p_ri,p_ir,c_r, c_i,s_b_imag_matrix[jj] ); fflush(stdout);

        // cout << "4" <<jac[0][0] << endl;
        // if(isnan(jac[0][0]))
        // {    printf("jac[0][0] %f,jj %f \n", jac[0][0], jj ); fflush(stdout);
        //     cin >> test;
        // }
        
        fi[0] += pow(c_r,2) + pow(c_i,2);
        for(int nn= 0; nn < s_dof_tot_mask; ++nn)
        { 
            //printf("jac[0][%i] %f,jac[0][nn+s_dof_tot_mask] %f \n", nn,jac[0][nn], jac[0][nn+s_dof_tot_mask] ); fflush(stdout);
            jac[0][nn] += (2)*s_A_real_matrix[jj][nn]*c_r + (2)*s_A_imag_matrix[jj][nn]*c_i;
            jac[0][nn+s_dof_tot_mask] += (2)*s_A_imag_matrix[jj][nn]*c_r + (2)*s_A_real_matrix[jj][nn]*c_i;
        }
        // if(isnan(jac[0][0]))
        // {    printf("jac[0][0] %f,jj %f \n", jac[0][0], jj ); fflush(stdout);
        //     cin >> test;
        // }
    }
    

    for(long kk= 0; kk < s_dof_tot_mask; ++kk)
    {
        double sqrs = pow(x[kk],2) + pow(x[kk+s_dof_tot_mask],2);
        fi[kk+1] = sqrt(sqrs);
        jac[kk+1][kk] = pow(sqrs, -0.5)*x[kk];
        jac[kk+1][kk+s_dof_tot_mask] = pow(sqrs, -0.5)*x[kk+s_dof_tot_mask];

        //printf("jac[kk+1][kk] %f,jac[kk+1][kk+s_dof_tot_mask]  %f, fi[kk+1] %f\n", jac[kk+1][kk], jac[kk+1][kk+s_dof_tot_mask] ,fi[kk+1]  ); fflush(stdout);
    }

    for(long kk= s_dof_tot_mask; kk < s_dof_tot_mask*3; ++kk)
    {
        fi[kk+1] = x[kk-s_dof_tot_mask];
        jac[kk+1][kk-s_dof_tot_mask] = 1.0;

        //printf("jac[kk+1][kk] %f,jac[kk+1][kk+s_dof_tot_mask]  %f, fi[kk+1] %f\n", jac[kk+1][kk], jac[kk+1][kk+s_dof_tot_mask] ,fi[kk+1]  ); fflush(stdout);
    }


}

static void nlcfunc2_jac_test(const real_1d_array &x, real_1d_array &fi, real_2d_array &jac, void *ptr)
{
    //
    // this callback calculates
    //
    //     f0(x0,x1,x2) = x0+x1
    //     f1(x0,x1,x2) = x2-exp(x0)
    //     f2(x0,x1,x2) = x0^2+x1^2-1
    //
    // and Jacobian matrix J = [dfi/dxj]
    //
    fi[0] = x[0]+x[1];
    fi[1] = x[2]-exp(x[0]);
    fi[2] = x[0]*x[0] + x[1]*x[1] - 1.0;
    jac[0][0] = 1.0;
    jac[0][1] = 1.0;
    jac[0][2] = 0.0;
    jac[1][0] = -exp(x[0]);
    jac[1][1] = 0.0;
    jac[1][2] = 1.0;
    jac[2][0] = 2*x[0];
    jac[2][1] = 2*x[1];
    jac[2][2] = 0.0;
}

void mask::Assemble_Solve_Output_Complex_1D_k(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val)
{
  printf("\nstart 1D_k mask matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  eigIdx = eIdxIpt;

  for (long ii = 0; ii < matSize_mask; ++ ii) mat_mask_1Dk_c[ii] = 0.0;
  for (long ii = 0; ii < dof_tot_lyot; ++ ii) rhs_mask_1Dk_c[ii] = 0.0;

  long progressCnt = 0, progress = 0;
  printf("Matrix Assembly:\n");fflush(stdout);

  #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long inode = 0; inode < nodNum; ++ inode) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/nodNum);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }
    
    long threadID = omp_get_thread_num();

    long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
    if (rowdof <  0) {printf("\n\nMask Design -- Lyot dof label error.\n\n");fflush(stdout);exit(1);}
    if (rowdof >= dof_tot_lyot) continue;
    
    std::vector<double>   jj_mat;

    nym::Vector<double,3> splxPil;       // simplex coordinate
    nym::Vector<double,2> splxSrc;                // simplex coordinate
    double                wtSrc, wtPil;    // weights
    nym::Vector<double,3> rFld,  rPil;            // field position vector
    double                rSrc;                   // source position (k)
    std::vector<double>   jSfun,  jPfun;  // testing and basis functions
    double                jacSrc, jacPil; // Jacobian
    std::vector<long>     coldofs(dim_node_1D), pildofs(dim_node);
    long                  dof;

    double eigenfunc = 0.0;

    rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

    for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

      jj_mat.assign(dim_node_1D,0.0);
      for (long jj=0; jj<dim_node_1D; ++jj) coldofs[jj] = maskColIdx + jj;

      for (long jj=0; jj<nplb; ++jj) {

        splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
        lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
        wtSrc = plb.data(jj,1)*jacSrc;
        jSfun.resize(dim_node_1D);
        for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

        // =============================================================
        // Calculate the Hankel transform of pupil
        double kernel = 0.0;
        if (param->pupil_opt == 1 && param->task_opt == 2) { // Circular Pupil
          double R = param->pupil_radius;
          double r = std::sqrt(rFld(0)*rFld(0)+rFld(1)*rFld(1)+rFld(2)*rFld(2));
          kernel = kernel_func(rSrc, r, R);
        }
        else { // Pupil in general shape
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
              long cIdx = pupil_faces[pIdx];
            
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
            
              for (long kk=0; kk<npqb; ++kk) {
            
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
            
                double pilFunc = kernel_func(0,rFld,rPil,rSrc);
            
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
        }
        // =============================================================

        for (long nn=0; nn<dim_node_1D; ++nn)
          jj_mat[nn] += jSfun[nn]*kernel*wtSrc;
      }

      for (long nn=0; nn<dim_node_1D; ++nn) {
        long coldof = coldofs[nn];
        if (coldof == -1) continue;
        mat_mask_1Dk_c[rowdof*dof_tot_mask+coldof] += jj_mat[nn];
      }
    }

    if (nodes_pupil[inode].pupil) {
      if (dof_nodes_pupil[inode].dof) {
        long dof = dof_nodes_pupil[inode].dofIdx;
        rhs_mask_1Dk_c[rowdof] = eig_Vec[dof*num_eig+eigIdx];
      }
      else {
        long n0   = dof_nodes_pupil[inode].vertices[0];
        long n1   = dof_nodes_pupil[inode].vertices[1];
        long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
        long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
        rhs_mask_1Dk_c[rowdof] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
      }
    }

  }

  //Write_1D_k_mat_vec(pupilDirName, dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk);

  // =========================================
  t1 = omp_get_wtime();

  if (param->mask_opt_bounded == 0)
  {

    //test code
    printf("\nstart test code, output should be [-0.70710,-0.70710,0.49306]...\n");fflush(stdout);
    //
    real_1d_array x0 = "[0,0,0]";
    real_1d_array s = "[1,1,1]";
    double epsx = 0.000001;
    ae_int_t maxits = 0;
    minnlcstate state;
    minnlcreport rep;
    real_1d_array x1;

    //
    // Create optimizer object and tune its settings:
    // * epsx=0.000001  stopping condition for inner iterations
    // * s=[1,1]        all variables have unit scale
    // * upper limit on step length is specified (to avoid probing locations where exp() is large)
    //
    minnlccreate(3, x0, state);
    minnlcsetcond(state, epsx, maxits);
    minnlcsetscale(state, s);
    minnlcsetstpmax(state, 10.0);

    //
    // Choose  one  of  nonlinear  programming  solvers  supported  by  MINNLC
    // optimizer.
    //
    // As of ALGLIB 4.01, the default (and recommended)  option  is to  use  a
    // large-scale filter-based SQP solver, which can utilize sparsity of  the
    // problem and uses a limited-memory BFGS update in order to  be  able  to
    // deal with thousands of variables.
    //
    // Other options include:
    // * SQP-BFGS (the same filter SQP solver relying on a dense BFGS  update,
    //   not intended for anything beyond 100 variables)
    // * ORBIT solver, a derivative-free solver  for optimization of expensive
    //   functions that are smooth, but have no gradient available
    // * AUL2 solver (a large-scale augmented  Lagrangian  solver for problems
    //   with  cheap  target  functions)
    // * SL1QP and SL1QP-BFGS legacy solvers which are similar to filter-based
    //   SQP/SQP-BFGS, but use a less  robust  L1  merit  function  to  handle
    //   constraints
    //
    minnlcsetalgosqp(state);

    //
    // Set constraints:
    //
    // Since  version  4.01,  ALGLIB  supports  the  most  general  form of
    // nonlinear constraints: two-sided   constraints  NL<=C(x)<=NU,   with
    // elements being possibly infinite (means that this specific bound  is
    // ignored). It includes equality constraints,  upper/lower  inequality
    // constraints, range constraints. In particular, a pair of constraints
    //
    //        x2-exp(x0)       = 0
    //        x0^2 + x1^2 - 1 <= 0
    //
    // can be specified by passing NL=[0,-INF], NU=[0,0] to minnlcsetnlc2().
    //
    // Constraining functions themselves are passed as part  of  a  problem
    // Jacobian (see below).
    //
    real_1d_array nl = "[0,-inf]";
    real_1d_array nu = "[0,0]";
    minnlcsetnlc2(state, nl, nu);

    //
    // Optimize and test results.
    //
    // Optimizer object accepts vector function and its Jacobian, with first
    // component (Jacobian row) being target function, and next components
    // (Jacobian rows) being nonlinear equality and inequality constraints.
    //
    // So, our vector function has form
    //
    //     {f0,f1,f2} = { x0+x1 , x2-exp(x0) , x0^2+x1^2-1 }
    //
    // with Jacobian
    //
    //         [  +1      +1       0 ]
    //     J = [-exp(x0)  0        1 ]
    //         [ 2*x0    2*x1      0 ]
    //
    // with f0 being target function, f1 being equality constraint "f1=0",
    // f2 being inequality constraint "f2<=0".
    //
    alglib::minnlcoptimize(state, nlcfunc2_jac_test);
    minnlcresults(state, x1, rep);
    printf("%s\n\n", x1.tostring(2).c_str()); // EXPECTED: [-0.70710,-0.70710,0.49306]

    // std::string input_temp;
    // cin >> input_temp;


    // least squares solution
    printf("\nstart least square solution...\n");fflush(stdout);

    t1 = omp_get_wtime();
    double rcond = std::pow(10,-ls_rcond);
    printf("\n\n=============================================\n");fflush(stdout);
    printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);

    //  double *mat_temp; mat_temp = new double[matSize_mask];
    //  double *vec_temp; vec_temp = new double[dof_tot_lyot];
    std::complex<double> *mat_temp_c; mat_temp_c = new std::complex<double>[matSize_mask];
    std::complex<double> *vec_temp_c; vec_temp_c = new std::complex<double>[dof_tot_lyot];
     for (long ii = 0; ii < matSize_mask; ++ ii) mat_temp_c[ii] = mat_mask_1Dk_c[ii];
     for (long ii = 0; ii < dof_tot_lyot; ++ ii) vec_temp_c[ii] = rhs_mask_1Dk_c[ii];


    //should be unnecessary to declare since class property
    // alglib::real_2d_array A_real_matrix, A_imag_matrix;
    // real_1d_array b_real_matrix,b_imag_matrix, x_total_matrix;
    
    A_real_matrix.setlength(dof_tot_mask,dof_tot_lyot);
    A_imag_matrix.setlength(dof_tot_mask,dof_tot_lyot);

    b_real_matrix.setlength(dof_tot_mask);
    b_imag_matrix.setlength(dof_tot_mask);
    // printf("\nsize of matSize_mask: %i vs A matrix %i!\n", matSize_mask, dof_tot_mask*dof_tot_lyot);fflush(stdout);
    // printf("\nsize of dof_tot_mask: %i vs dof_tot_lyot %i!\n", dof_tot_mask, dof_tot_lyot);fflush(stdout);

    for (long ii = 0; ii < dof_tot_mask; ++ii)
    {    for (long kk = 0; kk < dof_tot_lyot; ++kk)
        {std::complex<double>  temp_mat = mat_temp_c[dof_tot_mask*ii + kk];
           A_real_matrix[ii][kk] = temp_mat.real();
           A_imag_matrix[ii][kk] = temp_mat.imag();
        //    printf("\nkk: %i ii:%i %f %f!\n", kk,ii, temp_mat.real(), temp_mat.imag());fflush(stdout);
        }
      
        std::complex<double>  temp_vec = vec_temp_c[ii];
        b_real_matrix[ii]=temp_vec.real();
        b_imag_matrix[ii]=temp_vec.imag();
        // printf("\nii: %i %f %f!\n", ii, temp_vec.real(), temp_vec.imag());fflush(stdout);
    }       

   
    //printf("\nHereB!\n");fflush(stdout);
    
    x_total_matrix.setlength(dof_tot_lyot*2); for (long ii = 0; ii < dof_tot_lyot*2; ++ii) x_total_matrix(ii) = 0.0;
                         
    // real_1d_array bndl = "[0.0]";
    // real_1d_array bndu = "[1.0]";

    // double epsx = 0.000001;
    // ae_int_t maxits = 0;
    // lsfitstate state;
    // lsfitreport rep;
    // double diffstep = 0.0001;
    // ae_int_t m, n, k;
    // m = dof_tot_lyot;
    // n = dof_tot_mask;
    // k = dof_tot_lyot;


    // lsfitcreatef(A_matrix, b_matrix, x_matrix, n, m, k, diffstep, state);
    // lsfitsetcond(state, epsx, maxits);
    // alglib::lsfitfit(state, function_cx_1_func);
    // lsfitresults(state, x_matrix, rep);

    //void function_cx_1_func(const complex_2d_array &A, const complex_2d_array &x,  const complex_2d_array &b, alglib::complex &func, ae_int_t m, ae_int_t n, ae_int_t k,void *ptr) 


    //long   rank = ls.d_least_square(ls_method, rcond, dof_tot_lyot, dof_tot_mask,...
    // (double *)mat_temp, (double *)vec_temp);
    //double resd = ls.d_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk, vec_temp);
   
    if ( dof_tot_lyot >= dof_tot_mask )
      for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dk_c[eIdxIpt*dof_tot_mask+ii] = std::complex<double>(x_total_matrix(ii),x_total_matrix(dof_tot_mask+ii) );
    else {
      for (long ii = 0; ii < dof_tot_lyot; ++ii) sln_mask_1Dk_c[eIdxIpt*dof_tot_mask+ii] = std::complex<double>(x_total_matrix(ii),x_total_matrix(dof_tot_lyot+ii) );
      for (long ii = dof_tot_lyot; ii < dof_tot_mask; ++ii) sln_mask_1Dk_c[eIdxIpt*dof_tot_mask+ii] = 0.0;
    }

    // if ( dof_tot_lyot >= dof_tot_mask )
    //   for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
    // else {
    //   for (long ii = 0;            ii < dof_tot_lyot; ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
    //   for (long ii = dof_tot_lyot; ii < dof_tot_mask; ++ii) sln_mask_1Dk[eIdxIpt*dof_tot_mask+ii] = 0.0;
    // }

    //Write_1D_k(pupilDirName, 0, rank, resd);

    delete [] mat_temp_c;
    delete [] vec_temp_c;

    printf("\n\nLeast square problem solved.\n" );fflush(stdout);
    printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
  }

  else
  {
    std::complex<double>  *mat_temp_c; mat_temp_c = new std::complex<double> [matSize_mask];
    std::complex<double> *vec_temp_c; vec_temp_c = new std::complex<double> [dof_tot_lyot];
    //double *mat_tem2; mat_tem2 = new double[matSize_mask];
    std::complex<double>  *vec_tem2_c; vec_tem2_c = new std::complex<double> [dof_tot_lyot];
    std::complex<double>  *sln_bond_c; sln_bond_c = new std::complex<double> [2*dof_tot_mask];
    std::complex<double>  *w_c;               w_c = new std::complex<double> [dof_tot_mask];
    long   *index;       index = new long[dof_tot_mask];
    double  rnorm;
    long    nsetp, ierr;
 
    delete [] sln_mask_1Dk_c;
    sln_mask_1Dk_c = new std::complex<double>[dof_tot_mask];

    // delete [] sln_mask_1Dk;
    // sln_mask_1Dk = double[dof_tot_mask];

    printf("\n==========================================================\n");fflush(stdout);
    
    for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
      sln_mask_1Dk_c[jj] = std::complex<double>(1.0,0.0);
    }

    lapack_solver ls;
    printf("\nResidual calculated using a flat-top FPM: \n");fflush(stdout);
    ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dk_c, rhs_mask_1Dk_c, sln_mask_1Dk_c);
    //printf("\n\n----------------------------------------------------------\n");fflush(stdout);
    

    
    //ls.d_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk, sln_mask_1Dk);
    printf("\n\n==========================================================\n");fflush(stdout);
 
    // a
    // for (long ii = 0; ii < dof_tot_lyot;  ++ ii) {
    //   for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
    //     mat_temp_c[jj*dof_tot_lyot+ii] = mat_mask_1Dk_c[ii*dof_tot_mask+jj]; // row-major to col-major
    //     //mat_tem2[jj*dof_tot_lyot+ii] = mat_mask_1Dk[ii*dof_tot_mask+jj]; // row-major to col-major
    //   }
    // }
    // // b
    // for (long ii = 0; ii < dof_tot_lyot; ++ ii) {
    //   vec_temp_c[ii] = rhs_mask_1Dk_c[ii];
    //   vec_tem2_c[ii] = rhs_mask_1Dk_c[ii];
    // }

    // std::complex<double> *mat_temp_c; mat_temp_c = new std::complex<double>[matSize_mask];
    // std::complex<double> *vec_temp_c; vec_temp_c = new std::complex<double>[dof_tot_lyot];
     for (long ii = 0; ii < matSize_mask; ++ ii) mat_temp_c[ii] = mat_mask_1Dk_c[ii];
     for (long ii = 0; ii < dof_tot_lyot; ++ ii) vec_temp_c[ii] = rhs_mask_1Dk_c[ii];


    // alglib::real_2d_array A_real_matrix, A_imag_matrix;
    // real_1d_array b_real_matrix,b_imag_matrix, x_total_matrix;
    
    A_real_matrix.setlength(dof_tot_lyot,dof_tot_mask);
    A_imag_matrix.setlength(dof_tot_lyot,dof_tot_mask);

    b_real_matrix.setlength(dof_tot_lyot);
    b_imag_matrix.setlength(dof_tot_lyot);
    // printf("\nsize of matSize_mask: %i vs A matrix %i!\n", matSize_mask, dof_tot_mask*dof_tot_lyot);fflush(stdout);
    // printf("\nsize of dof_tot_mask: %i vs dof_tot_lyot %i!\n", dof_tot_mask, dof_tot_lyot);fflush(stdout);
    // I don't think I need to set row major to col major for the ALGLIB library
    for (long ii = 0; ii < dof_tot_lyot; ++ii)
    {    for (long kk = 0; kk < dof_tot_mask ; ++kk)
        {std::complex<double>  temp_mat = mat_temp_c[dof_tot_mask*ii + kk];
           A_real_matrix[ii][kk] = temp_mat.real();
           A_imag_matrix[ii][kk] = temp_mat.imag();
        //    printf("\nkk: %i ii:%i %f %f!\n", kk,ii, temp_mat.real(), temp_mat.imag());fflush(stdout);
        }
      
        std::complex<double>  temp_vec = vec_temp_c[ii];
        b_real_matrix[ii]=temp_vec.real();
        b_imag_matrix[ii]=temp_vec.imag();
        // printf("\nii: %i %f %f!\n", ii, temp_vec.real(), temp_vec.imag());fflush(stdout);
    } 

    // mask::s_dof_tot_mask = dof_tot_mask;
    // mask::s_dof_tot_lyot = dof_tot_lyot;
    // mask::s_A_real_matrix=A_real_matrix; mask::s_A_imag_matrix=A_imag_matrix;
    // mask::s_b_real_matrix=b_real_matrix;  mask::s_b_imag_matrix=b_imag_matrix;

    s_dof_tot_mask = dof_tot_mask;
    s_dof_tot_lyot = dof_tot_lyot;
    s_A_real_matrix=A_real_matrix; s_A_imag_matrix=A_imag_matrix;
    s_b_real_matrix=b_real_matrix;  s_b_imag_matrix=b_imag_matrix;

   // cout << "A matrix ptr" << &s_A_real_matrix << endl;

//   std::string fileName = "/home/laila/C_Sim/VTK_All_Planes/A_real";
//   ofstream outputFile(fileName.c_str());

//   for (long ii = 0; ii < dof_tot_mask; ++ii)
//   {    for (long kk = 0; kk < dof_tot_lyot; ++kk)
//       {
//         outputFile << s_A_real_matrix[ii][kk] << ", ";
//       }
//       outputFile << endl;
//   }

//   outputFile.close();

//   fileName = "/home/laila/C_Sim/VTK_All_Planes/A_imag";
//   ofstream outputFile2(fileName.c_str());
//   for (long ii = 0; ii < dof_tot_mask; ++ii)
//   {    for (long kk = 0; kk < dof_tot_lyot; ++kk)
//       {
//         outputFile2 << s_A_imag_matrix[ii][kk] << ", ";
//       }
//       outputFile2 << endl;
//   }


//   outputFile.close();

//   fileName = "/home/laila/C_Sim/VTK_All_Planes/b_real";
//   ofstream outputFile3(fileName.c_str());

//   for (long ii = 0; ii < dof_tot_mask; ++ii)
//   {    
//         outputFile3<< s_b_real_matrix[ii] << endl;
//   }

//   outputFile3.close();

//  fileName = "/home/laila/C_Sim/VTK_All_Planes/b_imag";
//   ofstream outputFile4(fileName.c_str());
//   for (long ii = 0; ii < dof_tot_mask; ++ii)
//   {    
//         outputFile4 << s_b_imag_matrix[ii] << endl;
//   }


//   outputFile4.close();
// s_A_real_matrix.setcontent(A_real_matrix); s_A_imag_matrix.setcontent(A_imag_matrix); ;
// s_b_real_matrix.setcontent(b_real_matrix);  s_b_imag_matrix.setcontent(b_imag_matrix); ;   

    // x
    //  printf("\nsize of dof_tot_mask: %i vs dof_tot_lyot %i!\n", dof_tot_mask, dof_tot_lyot);fflush(stdout);
    
    real_1d_array nl, nu, scale;

    x_total_matrix.setlength(dof_tot_mask*2); 
    nl.setlength(dof_tot_mask*3); 
    nu.setlength(dof_tot_mask*3); 
    scale.setlength(dof_tot_mask*2); 

    for (long ii = 0; ii < dof_tot_mask*2; ++ii) 
    {
        x_total_matrix(ii) = 0.5; //inital guess
        scale(ii) = 1.0; //scaling factor
    }

    for (long ii = 0; ii < dof_tot_mask*3; ++ii) 
    {
        nl(ii) = 0.0; // lower bound, inclusive 
        nu(ii) = 1.0; //upper bound, inclusive
    }
    
      
    double epsx = 0.000001;
    ae_int_t maxits = 0;
    minnlcstate state;
    minnlcreport rep;
    real_1d_array x_results;
   try{

    // for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
    //   sln_bond_c[jj*2  ] = lower_bond;
    //   sln_bond_c[jj*2+1] = upper_bond;
    //   sln_mask_1Dk_c[jj] = 0.5; // initial value
    // }
 
    printf("\nstart Bounded-Variable Least-Squares (BVLS) solution...\n");fflush(stdout);
 
    t1 = omp_get_wtime();

    minnlccreate(dof_tot_mask * 2, x_total_matrix, state);
    minnlcsetcond(state, epsx, maxits);
    minnlcsetscale(state, scale);
    minnlcsetstpmax(state, 10.0);

    minnlcsetalgosqp(state);
    minnlcsetnlc2(state, nl, nu);


    //cout << "A[0][0] = " << s_A_real_matrix[0][0] << endl;
    alglib::minnlcoptimize(state, mask1Dk_func_jac);
    minnlcresults(state, x_results, rep);

    std:: cout << endl <<  rep.terminationtype << endl;

    
    printf("\n%s\n", x_results.tostring(2).c_str());
    }
    catch(alglib::ap_error alglib_exception)
    {
        printf("ALGLIB exception with message '%s'\n", alglib_exception.msg.c_str());
        
    } 
  



    //bvls_(&dof_tot_lyot, &dof_tot_mask, mat_temp, vec_temp, sln_bond, sln_mask_1Dk, &rnorm, &nsetp, w, index, &ierr);
    //bvls_report_(&dof_tot_lyot, &dof_tot_mask, mat_tem2, vec_tem2, sln_bond, sln_mask_1Dk_c, &rnorm, &nsetp, w, index, &ierr);
    printf("\n==========================================================\n");fflush(stdout);
    //bvls_summary_(&dof_tot_lyot, vec_tem2, &rnorm, &nsetp, &ierr);
    printf("\n==========================================================");fflush(stdout);
 
    printf("\n\nLeast square problem solved.\n" );fflush(stdout);
    printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 

    for (long ii = 0; ii < dof_tot_mask; ++ii) 
    {
        sln_mask_1Dk_c[ii] = std::complex<double>(x_results[ii],x_results[ii+dof_tot_mask]);
        
    }


    printf("\nResidual calculated using an optimized FPM: \n");fflush(stdout);
    double resd = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dk_c, rhs_mask_1Dk_c, sln_mask_1Dk_c);
    printf("\n\n----------------------------------------------------------\n");fflush(stdout);
    
    Write_1D_k_complex(pupilDirName, 0, 0, resd);
 
    delete [] mat_temp_c;
    delete [] vec_temp_c;
    //delete [] mat_tem2;
    delete [] vec_tem2_c;
    delete [] sln_bond_c;
    delete [] w_c;
    delete [] index;
    
  }


  // =========================================
  printf("\nstart pupil incident and scattered fields export...\n");fflush(stdout);

  t1 = omp_get_wtime();

  long expNum = 3; // Number of export quantities

  float ** fieldExp;
  fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) {
    fieldExp[ii] = new float [nodNum]; //scalar
    #pragma omp parallel for default(none) shared(ii, nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[ii][jj] = 0.0;
  }

  printf("\nexporting scatter result: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      if (nodes_pupil[inode].res_out) {

        if (nodes_pupil[inode].pupil) {
          if (dof_nodes_pupil[inode].dof) {
            long dof = dof_nodes_pupil[inode].dofIdx;
            fieldExp[0][inode] = eig_Vec[dof*num_eig+eigIdx];
          }
          else {
            long n0   = dof_nodes_pupil[inode].vertices[0];
            long n1   = dof_nodes_pupil[inode].vertices[1];
            long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
            long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
            fieldExp[0][inode] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
          }
        }

        else { // a node outside the pupil plane

          nym::Vector<double,3> splxSrc;   // simplex coordinate
          nym::Vector<double,3> rFld,rSrc; // field position vector
          std::vector<double>   jSfun;     // basis functions
          double                jacSrc;    // Jacobian
          double                wtSrc;     // weights
          double                eigenfunc; // eigen function
          double                kernel;    // kernel of integration
          long                  dof;

          eigenfunc = 0.0;
          rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

          for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

            long colIdx = pupil_faces[pupilRowIdx];

            for (long jj=0; jj<npqa; ++jj) {

              splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
              tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil,jacSrc);
              wtSrc = pqa.data(jj,3)*0.5*jacSrc;
              node_func_point(splxSrc, dim_node, jSfun);

              kernel = kernel_func(1,rFld,rSrc,K0);

              for (long nn=0; nn<dim_node; ++nn) {
                dof = dof_nodes_pupil[faces_pupil[colIdx].vertices[nn]].dofIdx;
                if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
                eigenfunc += jSfun[nn]*kernel*wtSrc*eig_Vec[dof*num_eig+eigIdx];
              }

            }

          }

          fieldExp[0][inode] = eigenfunc / eigValue;

        }

      }

      //else { // boundary nodes_pupil
      //  fieldExp[0][inode] = std::numeric_limits<double>::quiet_NaN();
      //}

    }

    // == Calculate Scatter ==

    std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_lyot];

    for (int idx = 0; idx < 1; ++idx) {

      printf("\n\nCharge Index: %i\n", idx+1);fflush(stdout);

      //for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dk_c[ii] = sln_array[idx][ii];

      CBLAS_TRANSPOSE transa = CblasNoTrans;
      double alpha = 1.0, beta  = 0.0;
      // y := alpha*A*x + beta*y
      cblas_zgemv ( CblasRowMajor, transa, dof_tot_lyot, dof_tot_mask, &alpha, mat_mask_1Dk_c, dof_tot_mask, sln_mask_1Dk_c, 1, &beta, vec_temp, 1);
     
      for (long inode = 0; inode < nodNum; ++ inode) {
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
       // if (rowdof >= dof_tot_lyot) continue;
        fieldExp[idx+1][inode] = std::abs(vec_temp[rowdof]);
      }
     
      progressCnt = 0; progress = 0;
      #pragma omp parallel for default(none) shared(idx,std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
      for (long inode = 0; inode < nodNum; ++ inode) {
     
        #pragma omp critical
        {
          long pgs = long(progressCnt*100/nodNum);
          if (pgs == progress) {
            printf("%i%% ", progress);fflush(stdout);
            ++ progress;
          }
          ++progressCnt;
        }
     
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
        //if (rowdof < dof_tot_lyot) continue;
       
        long threadID = omp_get_thread_num();
       
        nym::Vector<double,3> splxPil;         // simplex coordinate
        nym::Vector<double,2> splxSrc;         // simplex coordinate
        double                wtSrc, wtPil;    // weights
        nym::Vector<double,3> rFld,  rPil;     // field position vector
        double                rSrc;            // source position (k)
        std::vector<double>   jSfun,  jPfun;   // testing and basis functions
        double                jacSrc, jacPil;  // Jacobian
        std::vector<long>     pildofs(dim_node);
        long                  dof;
     
        std::complex<double> eigenfunc = 0.0;
     
        rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];
     
        for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {
     
          for (long jj=0; jj<nplb; ++jj) {
     
            splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
            lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
            wtSrc = plb.data(jj,1)*jacSrc;
            jSfun.resize(dim_node_1D);
            for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];
     
            // =============================================================
            // Calculate the kernal of integration
            std::complex<double> kernel = 0.0;
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
              long cIdx = pupil_faces[pIdx];
            
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
            
              for (long kk=0; kk<npqb; ++kk) {
            
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
            
                std::complex<double> pilFunc = std::complex<double>(kernel_func(0,rFld,rPil,rSrc),0.0);
            
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
            // =============================================================
     
            for (long nn=0; nn<dim_node_1D; ++nn) {
              dof =  (maskColIdx + nn) % num_mask;
              if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
              eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dk_c[dof];
            }
          }
        }
     
        fieldExp[idx+1][inode] = std::abs(eigenfunc);
        fieldExp[idx+2][inode] = fieldExp[idx][inode] - fieldExp[idx+1][inode];
      }
     
    }



    delete [] vec_temp;


    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Scatter"); export_names[0] = export_name_strings[0].c_str();
    // for (long jj = 0; jj < charge_repeat; ++ jj) {
 
    //   long idx;
    //   if (charge_repeat == 1) idx = param->mask_charge;
    //   else                    idx = jj + 1;
 
    //   export_name_strings[jj+1] = ("Scatter_" + std::to_string(idx));
    //   export_names[jj+1] = export_name_strings[jj+1].c_str();
    // }
    export_name_strings[1] = ("Incident" );
    export_names[1] = export_name_strings[1].c_str();

    export_name_strings[2] = ("Total" );
    export_names[2] = export_name_strings[2].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    //std::stringstream i_ss;
    //i_ss << iterCnt;
    //std::string i_str(i_ss.str());

    std::string fileName = maskDirName + "/MaskDesign_K_complex_Scattered_" + f_str; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_pupil, nodNum,
                                  faces_pupil, triNum, export_names.data(), fieldExp, expNum);
  

  printf("\n\neigen-values, incident, and scattered fields exported.\n");fflush(stdout);
  printf("\ntime for scatter export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
  

//     double *vec_temp; vec_temp = new double[dof_tot_lyot];

//     CBLAS_TRANSPOSE transa = CblasNoTrans;
//     double alpha = 1.0, beta  = 0.0;
//     // y := alpha*A*x + beta*y
//     cblas_dgemv ( CblasRowMajor, transa, dof_tot_lyot, dof_tot_mask, alpha, mat_mask_1Dk, dof_tot_mask, sln_mask_1Dk_c, 1, beta, vec_temp, 1);

//     for (long inode = 0; inode < nodNum; ++ inode) {
//       long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
//       if (rowdof >= dof_tot_lyot) continue;
//       fieldExp[1][inode] = vec_temp[rowdof];
//     }

//     delete [] vec_temp;

//     progressCnt = 0; progress = 0;
//     #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
//     for (long inode = 0; inode < nodNum; ++ inode) {

//       #pragma omp critical
//       {
//         long pgs = long(progressCnt*100/nodNum);
//         if (pgs == progress) {
//           printf("%i%% ", progress);fflush(stdout);
//           ++ progress;
//         }
//         ++progressCnt;
//       }

//       long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
//       if (rowdof < dof_tot_lyot) continue;
     
//       long threadID = omp_get_thread_num();
     
//       nym::Vector<double,3> splxPil;       // simplex coordinate
//       nym::Vector<double,2> splxSrc;                // simplex coordinate
//       double                wtSrc, wtPil;    // weights
//       nym::Vector<double,3> rFld,  rPil;            // field position vector
//       double                rSrc;                   // source position (k)
//       std::vector<double>   jSfun,  jPfun;  // testing and basis functions
//       double                jacSrc, jacPil; // Jacobian
//       std::vector<long>     pildofs(dim_node);
//       long                  dof;

//       alglib::complex eigenfunc = 0.0;

//       rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

//       for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

//         for (long jj=0; jj<nplb; ++jj) {

//           splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
//           lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
//           wtSrc = plb.data(jj,1)*jacSrc;
//           jSfun.resize(dim_node_1D);
//           for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

//           // =============================================================
//           // Calculate the Hankel transform of pupil
//           double kernel = 0.0;
//           if (param->pupil_opt == 1 && param->task_opt == 2) { // Circular Pupil
//             double R = param->pupil_radius;
//             double r = std::sqrt(rFld(0)*rFld(0)+rFld(1)*rFld(1)+rFld(2)*rFld(2));
//             kernel = kernel_func(rSrc, r, R);
//           }
//           else { // Pupil in general shape
//             for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
//               long cIdx = pupil_faces[pIdx];
            
//               for (long j=0; j<dim_node; ++j) {
//                 pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
//                 if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
//               }
            
//               for (long kk=0; kk<npqb; ++kk) {
            
//                 splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
//                 tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
//                 wtPil = pqb.data(kk,3)*0.5*jacPil;
//                 node_func_point(splxPil, dim_node, jPfun);
            
//                 double pilFunc = kernel_func(0,rFld,rPil,rSrc);
            
//                 for (long nn=0; nn<dim_node; ++nn)
//                 {
//                   kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
//                 }
//               }
//             }
//           }
//           // =============================================================

//           for (long nn=0; nn<dim_node_1D; ++nn) {
//             dof =  maskColIdx + nn;
//             if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
//             eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dk_c[dof];
//           }
//         }
//       }

//       fieldExp[1][inode] = eigenfunc;

//     }


//     std::vector< const char* > export_names;
//     std::vector< std::string > export_name_strings;
//     export_names.resize(expNum);
//     export_name_strings.resize(expNum);
//     export_name_strings[0] = ("Incident"); export_names[0] = export_name_strings[0].c_str();
//     export_name_strings[1] = ("Scatter");  export_names[1] = export_name_strings[1].c_str();

//     std::stringstream f_ss;
//     f_ss << num_eig-eigIdx; // starts from 1
//     std::string f_str(f_ss.str());

//     //std::stringstream i_ss;
//     //i_ss << iterCnt;
//     //std::string i_str(i_ss.str());

//     std::string fileName = maskDirName + "/MaskDesign_k_Scattered_" + f_str; // + "_iter_" + i_str;

//     vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_pupil, nodNum,
//                                   faces_pupil, triNum, export_names.data(), fieldExp, expNum);
//   }

//   printf("\n\neigen-values, incident, and scattered fields exported.\n");fflush(stdout);
//   printf("\ntime for scatter export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
  
  }
}


void mask::Assemble_Solve_Output_1D_phi(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val)
{
  printf("\nstart 1D_phi mask matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  eigIdx = eIdxIpt;

  for (long ii = 0; ii < matSize_mask; ++ ii) mat_mask_1Dphi[ii] = 0.0;
  for (long ii = 0; ii < dof_tot_lyot; ++ ii) rhs_mask_1Dphi[ii] = 0.0;

  long progressCnt = 0, progress = 0;
  printf("Matrix Assembly:\n");fflush(stdout);

  #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long inode = 0; inode < nodNum; ++ inode) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/nodNum);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }
    
    long threadID = omp_get_thread_num();

    long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
    if (rowdof <  0) {printf("\n\nMask Design -- Lyot dof label error.\n\n");fflush(stdout);exit(1);}
    if (rowdof >= dof_tot_lyot) continue;
    
    std::vector<std::complex<double> >  jj_mat;

    nym::Vector<double,3> splxPil;         // simplex coordinate
    nym::Vector<double,2> splxSrc;         // simplex coordinate
    double                wtSrc, wtPil;    // weights
    nym::Vector<double,3> rFld,  rPil;     // field position vector
    double                rSrc;            // source position (k)
    std::vector<double>   jSfun,  jPfun;   // testing and basis functions
    double                jacSrc, jacPil;  // Jacobian
    std::vector<long>     coldofs(dim_node_1D), pildofs(dim_node);
    //long                  dof;

    //std::complex<double> eigenfunc = 0.0;

    rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

    for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

      jj_mat.assign(dim_node_1D,0.0);
      //long colIdx = maskColIdx;
      for (long jj=0; jj<dim_node_1D; ++jj) coldofs[jj] = (maskColIdx + jj) % num_mask;

      for (long jj=0; jj<nplb; ++jj) {

        splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
        lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
        wtSrc = plb.data(jj,1)*jacSrc;
        jSfun.resize(dim_node_1D);
        for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

        // =============================================================
        // Calculate the kernal of integration
        std::complex<double> kernel = 0.0;
        for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
        
          long cIdx = pupil_faces[pIdx];
        
          for (long j=0; j<dim_node; ++j) {
            pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
            if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
          }
        
          for (long kk=0; kk<npqb; ++kk) {
        
            splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
            tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
            wtPil = pqb.data(kk,3)*0.5*jacPil;
            node_func_point(splxPil, dim_node, jPfun);
        
            std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);
        
            for (long nn=0; nn<dim_node; ++nn)
            {
              kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
            }
          }
        }
        // =============================================================

        for (long nn=0; nn<dim_node_1D; ++nn)
          jj_mat[nn] += jSfun[nn]*kernel*wtSrc;
      }

      for (long nn=0; nn<dim_node_1D; ++nn) {
        long coldof = coldofs[nn];
        if (coldof == -1) continue;
        mat_mask_1Dphi[rowdof*dof_tot_mask+coldof] += jj_mat[nn];
      }
    }

    if (nodes_pupil[inode].pupil) {
      if (dof_nodes_pupil[inode].dof) {
        long dof = dof_nodes_pupil[inode].dofIdx;
        rhs_mask_1Dphi[rowdof] = eig_Vec[dof*num_eig+eigIdx];
      }
      else {
        long n0   = dof_nodes_pupil[inode].vertices[0];
        long n1   = dof_nodes_pupil[inode].vertices[1];
        long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
        long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
        rhs_mask_1Dphi[rowdof] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
      }
    }

  }

  printf("\ntime for matrix assembly: %f.\n",omp_get_wtime()-t1);fflush(stdout);

  //Write_1D_phi_mat_vec(pupilDirName, dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk);

  // =========================================

  long charge_repeat;
  std::vector<std::vector<std::complex<double> > > sln_array;
  std::vector<std::vector<double> > sln_array_amp, sln_array_pha;

  if (param->mask_opt_bounded == 0)
  {
    /* 
    t1 = omp_get_wtime();
 
    std::complex<double> *mat_temp; mat_temp = new std::complex<double>[matSize_mask];
    std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_lyot];
    for (long ii = 0; ii < matSize_mask;  ++ ii) mat_temp[ii] = mat_mask_1Dphi[ii];
    for (long ii = 0; ii < dof_tot_lyot;  ++ ii) vec_temp[ii] = rhs_mask_1Dphi[ii];

    printf("\n\n=============================================\n");fflush(stdout);
    printf("\nstart least square solution...\n");fflush(stdout);
 
    double rcond = std::pow(10,-ls_rcond);
    printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);

    long rank = ls.z_least_square(ls_method, rcond, dof_tot_lyot, dof_tot_mask, (std::complex<double> *)mat_temp, (std::complex<double> *)vec_temp);
 
    double res = 0.0;
    if (dof_tot_lyot>=dof_tot_mask) {
      for (long ii = 0;            ii < dof_tot_mask; ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
      for (long ii = dof_tot_mask; ii < dof_tot_lyot; ++ii) { res += std::norm(vec_temp[ii]); vec_temp[ii] = 0.0; }
    }
    else {
      for (long ii = 0;            ii < dof_tot_lyot; ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
      for (long ii = dof_tot_lyot; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = 0.0;
    }

    charge_repeat = 1;
    sln_array.resize(1); sln_array[0].resize(dof_tot_mask);
    for (long ii = 0; ii < dof_tot_mask; ++ii) sln_array[0][ii] = sln_mask_1Dphi[ii];
 
    double resd = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_mask_1Dphi);

    Write_1D_phi(pupilDirName, 0, rank, resd);
 
    delete [] mat_temp;
    delete [] vec_temp;
 
    printf("\n\nLeast square residual is %g.\n", res);fflush(stdout);
    printf("\n\nLeast square problem solved.\n" );fflush(stdout);
    printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
    */
 
    {
      std::complex<double> *mat_temp; mat_temp = new std::complex<double>[matSize_mask];
      std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_lyot];
 
      delete [] sln_mask_1Dphi;
      ld_mask = 16;
      sln_mask_1Dphi = new std::complex<double>[dof_tot_mask*ld_mask];

      charge_repeat = ld_mask;
      sln_array.resize(ld_mask);
      for (int idx = 0; idx < ld_mask; ++idx) sln_array[idx].resize(dof_tot_mask);
 
      std::vector<long>   rank; rank.resize(ld_mask);
      std::vector<double> resd; resd.resize(ld_mask);
 
      for (int idx = 1; idx <= ld_mask; ++idx) {
 
        for (long ii = 0; ii < matSize_mask; ++ ii) mat_temp[ii] = mat_mask_1Dphi[ii];
        for (long ii = 0; ii < dof_tot_lyot; ++ ii) vec_temp[ii] = rhs_mask_1Dphi[ii];
 
        printf("\n\n=============================================\n");fflush(stdout);
        printf("\nstart least square solution...\n");fflush(stdout);
 
        t1 = omp_get_wtime();
 
        double rcond = std::pow(10,-idx); //if (idx == 0) rcond =0.99;
        printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);
 
        lapack_solver ls;
        rank[idx-1] = ls.z_least_square(ls_method, rcond, dof_tot_lyot, dof_tot_mask, (std::complex<double> *)mat_temp, (std::complex<double> *)vec_temp);
 
        double res = 0.0;
        if (dof_tot_lyot>=dof_tot_mask) {
          for (long ii = 0;            ii < dof_tot_mask; ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
          for (long ii = dof_tot_mask; ii < dof_tot_lyot; ++ii) { res += std::norm(vec_temp[ii]); vec_temp[ii] = 0.0; }
        }
        else {
          for (long ii = 0;            ii < dof_tot_lyot; ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
          for (long ii = dof_tot_lyot; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = 0.0;
        }
 
        for (long jj = 0; jj < dof_tot_mask;  ++ jj) sln_array[idx-1][jj] = sln_mask_1Dphi[(idx-1)*dof_tot_mask+jj];

        resd[idx-1] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_array[idx-1].data());
        //resd[idx-1] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, vec_temp);
 
        printf("\n\nLeast square residual is %g.\n", res);fflush(stdout);
        printf("\n\nLeast square problem solved.\n" );fflush(stdout);
        printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
      }
 
      Write_1D_phi_all(pupilDirName, ld_mask, rank.data(), resd.data());
 
      delete [] mat_temp;
      delete [] vec_temp;
    }
  }

  else
  {
    delete [] sln_mask_1Dphi;
    sln_mask_1Dphi = new std::complex<double>[dof_tot_mask];

    lapack_solver ls;

    printf("\n==========================================================\n");fflush(stdout);
    printf("\nResidual calculated using a flat-top FPM: \n");fflush(stdout);
    for (long jj = 0; jj < dof_tot_mask;  ++ jj) sln_mask_1Dphi[jj] = 1.0;

    ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_mask_1Dphi);
    printf("\n\n==========================================================\n");fflush(stdout);

    if (param->mask_charge == 0) charge_repeat = 6; // calculate charge number from 1 to 6
    else                         charge_repeat = 1;
 
    sln_array.resize(charge_repeat);
    sln_array_amp.resize(charge_repeat);
    sln_array_pha.resize(charge_repeat);
    for (int idx = 0; idx < charge_repeat; ++idx) sln_array[idx].resize(dof_tot_mask);
    for (int idx = 0; idx < charge_repeat; ++idx) sln_array_amp[idx].resize(dof_tot_mask);
    for (int idx = 0; idx < charge_repeat; ++idx) sln_array_pha[idx].resize(dof_tot_mask);

    std::vector<double> res_array; res_array.resize(charge_repeat);

    // solve the bounded problem
    for (int idx = 0; idx < charge_repeat; ++idx) { 

      t1 = omp_get_wtime();
     
      printf("\n==========================================================\n");fflush(stdout);
      printf("\nCharge Index: %i\n", idx+1);fflush(stdout);

      long charge;
      if (charge_repeat == 1) charge = param->mask_charge;
      else                    charge = idx+1;
      long dof = dof_tot_mask/charge;

      std::complex<double> *mat_temC; mat_temC = new std::complex<double>[dof_tot_lyot*dof];
      for (long ii = 0; ii < dof_tot_lyot*dof; ++ii) mat_temC[ii] = 0.0;
      for (long ii = 0; ii < dof_tot_lyot;  ++ ii) {   // row
        for (long kk = 0; kk < charge; ++kk) {
          for (long jj = 0; jj < dof;  ++ jj) { // col
            mat_temC[jj*dof_tot_lyot+ii] += mat_mask_1Dphi[ii*dof_tot_mask+kk*dof+jj]; // row-major to col-major
          }
        }
      }
     
      std::vector<std::complex<double> > colSum; colSum.assign(dof,0.0);
      for (long jj = 0; jj < dof;  ++ jj) { // col
        for (long ii = 0; ii < dof_tot_lyot;  ++ ii) {   // row
          colSum[jj] += mat_temC[jj*dof_tot_lyot+ii];
        }
      }
     
      double               *sln_mask_1D_amp = new double[dof];
      std::complex<double> *sln_mask_1D_pha = new std::complex<double>[dof];
     
      for (long jj = 0; jj < dof;  ++ jj)
        sln_mask_1D_pha[jj] = std::conj(colSum[jj])/std::abs(colSum[jj]);
     
      double *mat_temp; mat_temp = new double[dof_tot_lyot*dof];
      //double *mat_tem2; mat_tem2 = new double[dof_tot_lyot*dof];
      double *vec_temp; vec_temp = new double[dof_tot_lyot];
      double *vec_tem2; vec_tem2 = new double[dof_tot_lyot];
     
      double *sln_bond; sln_bond = new double[2*dof];
      double *w;               w = new double[dof];
      long   *index;       index = new long[dof];
      double  rnorm;
      long    nsetp, ierr;
     
      // a
      for (long jj = 0; jj < dof;  ++ jj) { // col
        for (long ii = 0; ii < dof_tot_lyot;  ++ ii) {   // row
          mat_temp[jj*dof_tot_lyot+ii] = std::real(mat_temC[jj*dof_tot_lyot+ii] * sln_mask_1D_pha[jj]);
        }
      }
      // b
      for (long ii = 0; ii < dof_tot_lyot; ++ ii) {
        vec_temp[ii] = std::real(rhs_mask_1Dphi[ii]);
        vec_tem2[ii] = std::real(rhs_mask_1Dphi[ii]);
      }
      // x
      for (long jj = 0; jj < dof;  ++ jj) {
        sln_bond[jj*2  ]    = lower_bond;
        sln_bond[jj*2+1]    = upper_bond;
        sln_mask_1D_amp[jj] = 0.5; // initial value
      }
     
      printf("\nstart Bounded-Variable Least-Squares (BVLS) solution...\n");fflush(stdout);
     
      bvls_(&dof_tot_lyot, &dof, mat_temp, vec_temp, sln_bond, sln_mask_1D_amp, &rnorm, &nsetp, w, index, &ierr);
      //bvls_report_(&dof_tot_lyot, &dof, mat_tem2, vec_tem2, sln_bond, sln_mask_1D_amp, &rnorm, &nsetp, w, index, &ierr);
      printf("\n----------------------------------------------------------\n");fflush(stdout);
      bvls_summary_(&dof_tot_lyot, vec_tem2, &rnorm, &nsetp, &ierr);
      printf("\n----------------------------------------------------------");fflush(stdout);
     
      for (long jj = 0; jj < dof;  ++ jj) {
        std::complex<double> tempSln = sln_mask_1D_amp[jj]*sln_mask_1D_pha[jj]; 
        for (long kk = 0; kk < charge; ++kk) {
          sln_mask_1Dphi[kk*dof+jj] = tempSln;
          sln_array_amp[idx][kk*dof+jj] = sln_mask_1D_amp[jj];
          sln_array_pha[idx][kk*dof+jj] = std::arg(sln_mask_1D_pha[jj]);
        }
      }
      for (long jj = 0; jj < dof_tot_mask;  ++ jj) sln_array[idx][jj] = sln_mask_1Dphi[jj];
     
      printf("\nResidual calculated using an optimized FPM: \n");fflush(stdout);
      res_array[idx] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_mask_1Dphi);
      printf("\n\n----------------------------------------------------------\n");fflush(stdout);
     
      printf("\nLeast square problem solved.\n" );fflush(stdout);
      printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
     
     
      delete [] mat_temC;
      delete [] sln_mask_1D_amp;
      delete [] sln_mask_1D_pha;
     
      delete [] mat_temp;
      delete [] vec_temp;
      //delete [] mat_tem2;
      delete [] vec_tem2;
      delete [] sln_bond;
      delete [] w;
      delete [] index;

    }

    //Write_1D_phi_charge(pupilDirName, charge_repeat, sln_array, res_array.data());
    Write_1D_phi_charge(pupilDirName, charge_repeat, sln_array_amp, sln_array_pha, res_array.data());

  }


  // =========================================
  printf("\nstart pupil incident and scattered fields export...\n");fflush(stdout);

  t1 = omp_get_wtime();

  long expNum = charge_repeat+1; // Number of export quantities

  float ** fieldExp;
  fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) {
    fieldExp[ii] = new float [nodNum]; //scalar
    #pragma omp parallel for default(none) shared(ii, nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[ii][jj] = 0.0;
  }

  printf("\nexporting scatter result: \n");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      if (nodes_pupil[inode].res_out) {

        if (nodes_pupil[inode].pupil) {
          if (dof_nodes_pupil[inode].dof) {
            long dof = dof_nodes_pupil[inode].dofIdx;
            fieldExp[0][inode] = eig_Vec[dof*num_eig+eigIdx];
          }
          else {
            long n0   = dof_nodes_pupil[inode].vertices[0];
            long n1   = dof_nodes_pupil[inode].vertices[1];
            long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
            long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
            fieldExp[0][inode] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
          }
        }

        else { // a node outside the pupil plane

          nym::Vector<double,3> splxSrc;   // simplex coordinate
          nym::Vector<double,3> rFld,rSrc; // field position vector
          std::vector<double>   jSfun;     // basis functions
          double                jacSrc;    // Jacobian
          double                wtSrc;     // weights
          double                eigenfunc; // eigen function
          double                kernel;    // kernel of integration
          long                  dof;

          eigenfunc = 0.0;
          rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

          for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

            long colIdx = pupil_faces[pupilRowIdx];

            for (long jj=0; jj<npqa; ++jj) {

              splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
              tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil,jacSrc);
              wtSrc = pqa.data(jj,3)*0.5*jacSrc;
              node_func_point(splxSrc, dim_node, jSfun);

              kernel = kernel_func(1,rFld,rSrc,K0);

              for (long nn=0; nn<dim_node; ++nn) {
                dof = dof_nodes_pupil[faces_pupil[colIdx].vertices[nn]].dofIdx;
                if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
                eigenfunc += jSfun[nn]*kernel*wtSrc*eig_Vec[dof*num_eig+eigIdx];
              }

            }

          }

          fieldExp[0][inode] = eigenfunc / eigValue;

        }

      }

      //else { // boundary nodes_pupil
      //  fieldExp[0][inode] = std::numeric_limits<double>::quiet_NaN();
      //}

    }

    // == Calculate Scatter ==

    delete [] sln_mask_1Dphi;
    sln_mask_1Dphi = new std::complex<double>[dof_tot_mask];

    std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_lyot];

    for (int idx = 0; idx < charge_repeat; ++idx) {

      printf("\n\nCharge Index: %i\n", idx+1);fflush(stdout);

      for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[ii] = sln_array[idx][ii];

      CBLAS_TRANSPOSE transa = CblasNoTrans;
      double alpha = 1.0, beta  = 0.0;
      // y := alpha*A*x + beta*y
      cblas_zgemv ( CblasRowMajor, transa, dof_tot_lyot, dof_tot_mask, &alpha, mat_mask_1Dphi, dof_tot_mask, sln_mask_1Dphi, 1, &beta, vec_temp, 1);
     
      for (long inode = 0; inode < nodNum; ++ inode) {
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
        if (rowdof >= dof_tot_lyot) continue;
        fieldExp[idx+1][inode] = std::abs(vec_temp[rowdof]);
      }
     
      progressCnt = 0; progress = 0;
      #pragma omp parallel for default(none) shared(idx,std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
      for (long inode = 0; inode < nodNum; ++ inode) {
     
        #pragma omp critical
        {
          long pgs = long(progressCnt*100/nodNum);
          if (pgs == progress) {
            printf("%i%% ", progress);fflush(stdout);
            ++ progress;
          }
          ++progressCnt;
        }
     
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
        if (rowdof < dof_tot_lyot) continue;
       
        long threadID = omp_get_thread_num();
       
        nym::Vector<double,3> splxPil;         // simplex coordinate
        nym::Vector<double,2> splxSrc;         // simplex coordinate
        double                wtSrc, wtPil;    // weights
        nym::Vector<double,3> rFld,  rPil;     // field position vector
        double                rSrc;            // source position (k)
        std::vector<double>   jSfun,  jPfun;   // testing and basis functions
        double                jacSrc, jacPil;  // Jacobian
        std::vector<long>     pildofs(dim_node);
        long                  dof;
     
        std::complex<double> eigenfunc = 0.0;
     
        rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];
     
        for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {
     
          for (long jj=0; jj<nplb; ++jj) {
     
            splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
            lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
            wtSrc = plb.data(jj,1)*jacSrc;
            jSfun.resize(dim_node_1D);
            for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];
     
            // =============================================================
            // Calculate the kernal of integration
            std::complex<double> kernel = 0.0;
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
              long cIdx = pupil_faces[pIdx];
            
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
            
              for (long kk=0; kk<npqb; ++kk) {
            
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
            
                std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);
            
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
            // =============================================================
     
            for (long nn=0; nn<dim_node_1D; ++nn) {
              dof =  (maskColIdx + nn) % num_mask;
              if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
              eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dphi[dof];
            }
          }
        }
     
        fieldExp[idx+1][inode] = std::abs(eigenfunc);
      }
     
    }

    delete [] vec_temp;


    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Incident"); export_names[0] = export_name_strings[0].c_str();
    for (long jj = 0; jj < charge_repeat; ++ jj) {
 
      long idx;
      if (charge_repeat == 1) idx = param->mask_charge;
      else                    idx = jj + 1;
 
      export_name_strings[jj+1] = ("Scatter_" + std::to_string(idx));
      export_names[jj+1] = export_name_strings[jj+1].c_str();
    }

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    //std::stringstream i_ss;
    //i_ss << iterCnt;
    //std::string i_str(i_ss.str());

    std::string fileName = maskDirName + "/MaskDesign_phi_Scattered_" + f_str; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_pupil, nodNum,
                                  faces_pupil, triNum, export_names.data(), fieldExp, expNum);
  }

  printf("\n\neigen-values, incident, and scattered fields exported.\n");fflush(stdout);
  printf("\ntime for scatter export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

static void mask1Dphi_func_jac(const real_1d_array &x, real_1d_array &fi, real_2d_array &jac, void *ptr)
{
    //
    //
    fi[0] = 0;  
    // cout << "A[0][0] " << s_A_real_matrix[0][0] << endl;  
    // cout << "s_dof " << s_dof << endl;  

     //all entries of jacobian should be 0 unless explicitly set
     for(int jj= 0; jj < (s_dof*3)+1; ++jj)
     {   
        for(int kk= 0; kk < s_dof*2; ++kk) 
            {jac[jj][kk] = 0.0;             }
     }

    for(int jj= 0; jj < s_dof_tot_lyot; ++jj)
    {   double p_rr=0.0,p_ii=0.0, p_ri=0.0,p_ir=0.0,c_r=0.0, c_i=0.0;
        
        for(int kk= 0; kk < s_dof; ++kk)
        {   
            p_rr += s_A_real_matrix[jj][kk] * x[kk];
            p_ii += s_A_imag_matrix[jj][kk] * x[kk+s_dof];
            p_ri += s_A_real_matrix[jj][kk] * x[kk+s_dof];
            p_ir += s_A_imag_matrix[jj][kk] * x[kk];
        }
       
      
        c_r = -s_b_real_matrix[jj] + p_rr - p_ii;      
        c_i = -s_b_imag_matrix[jj] + p_ir + p_ri;

        //printf("p_rr %f,p_ii %f, p_ri %f,p_ir %f,c_r %f, c_i %f s_b_imag_matrix[jj] %f\n", p_rr,p_ii, p_ri,p_ir,c_r, c_i,s_b_imag_matrix[jj] ); fflush(stdout);

        double tot = sqrt(pow(c_r,2) + pow(c_i,2));
        //fi[0] += sqrt(pow(c_r,2) + pow(c_i,2));
        fi[0] += pow(c_r,2) + pow(c_i,2);
        for(int nn= 0; nn < s_dof; ++nn)
        { 
            //printf("jac[0][%i] %f,jac[0][nn+s_dof] %f \n", nn,jac[0][nn], jac[0][nn+s_dof] ); fflush(stdout);
            // jac[0][nn] += ((2)*s_A_real_matrix[jj][nn]*c_r + (-2)*s_A_imag_matrix[jj][nn]*c_i)*0.5*pow(tot,-0.5);
            // jac[0][nn+s_dof] += ((2)*s_A_imag_matrix[jj][nn]*c_r + (2)*s_A_real_matrix[jj][nn]*c_i)*0.5*pow(tot,-0.5);
            jac[0][nn] += ((2)*s_A_real_matrix[jj][nn]*c_r + (-2)*s_A_imag_matrix[jj][nn]*c_i);
            jac[0][nn+s_dof] += ((2)*s_A_imag_matrix[jj][nn]*c_r + (2)*s_A_real_matrix[jj][nn]*c_i);
        
        }
    }
    //cout << "fi[0] " << fi[0] << endl;  

    for(long kk= 0; kk < s_dof; ++kk)
    {
        double sqrs = pow(x[kk],2) + pow(x[kk+s_dof],2);
        fi[kk+1] = sqrt(sqrs);
        jac[kk+1][kk] = pow(sqrs, -0.5)*x[kk];
        jac[kk+1][kk+s_dof] = pow(sqrs, -0.5)*x[kk+s_dof];
    }

    for(long kk= s_dof; kk < s_dof*3; ++kk)
    {
        fi[kk+1] = x[kk-s_dof];
        jac[kk+1][kk-s_dof] = 1.0;
    }
//     for(int jj= 0; jj < (s_dof)+1; ++jj)
//     {   
//        for(int kk= 0; kk < s_dof*2; ++kk) 
//            {jac[jj][kk] = 0.0;             }
//     }

//    for(int jj= 0; jj < s_dof_tot_lyot; ++jj)
//    {   double p_rr=0.0,p_ii=0.0, p_ri=0.0,p_ir=0.0,c_r=0.0, c_i=0.0;
       
//        for(int kk= 0; kk < s_dof; ++kk)
//        {   
//            p_rr += s_A_real_matrix[jj][kk] * x[kk];
//            p_ii += s_A_imag_matrix[jj][kk] * x[kk+s_dof];
//            p_ri += s_A_real_matrix[jj][kk] * x[kk+s_dof];
//            p_ir += s_A_imag_matrix[jj][kk] * x[kk];
//        }
      
     
//        c_r = -s_b_real_matrix[jj] + p_rr - p_ii;      
//        c_i = -s_b_imag_matrix[jj] + p_ir + p_ri;

//        //printf("p_rr %f,p_ii %f, p_ri %f,p_ir %f,c_r %f, c_i %f s_b_imag_matrix[jj] %f\n", p_rr,p_ii, p_ri,p_ir,c_r, c_i,s_b_imag_matrix[jj] ); fflush(stdout);

//        double tot = sqrt(pow(c_r,2) + pow(c_i,2));
//        //fi[0] += sqrt(pow(c_r,2) + pow(c_i,2));
//        fi[0] += pow(c_r,2) + pow(c_i,2);
//        for(int nn= 0; nn < s_dof; ++nn)
//        { 
//            //printf("jac[0][%i] %f,jac[0][nn+s_dof] %f \n", nn,jac[0][nn], jac[0][nn+s_dof] ); fflush(stdout);
//         //    jac[0][nn] += ((2)*s_A_real_matrix[jj][nn]*c_r + (-2)*s_A_imag_matrix[jj][nn]*c_i)*0.5*pow(tot,-0.5);
//         //    jac[0][nn+s_dof] += ((2)*s_A_imag_matrix[jj][nn]*c_r + (2)*s_A_real_matrix[jj][nn]*c_i)*0.5*pow(tot,-0.5);
//            jac[0][nn] += ((2)*s_A_real_matrix[jj][nn]*c_r + (-2)*s_A_imag_matrix[jj][nn]*c_i);
//            jac[0][nn+s_dof] += ((2)*s_A_imag_matrix[jj][nn]*c_r + (2)*s_A_real_matrix[jj][nn]*c_i);
       
//        }
//    }
//    cout << "fi[0] " << fi[0] << endl;  

//    for(long kk= 0; kk < s_dof; ++kk)
//    {
//        double sqrs = pow(x[kk],2) + pow(x[kk+s_dof],2);
//        fi[kk+1] = sqrt(sqrs);
//        jac[kk+1][kk] = pow(sqrs, -0.5)*x[kk];
//        jac[kk+1][kk+s_dof] = pow(sqrs, -0.5)*x[kk+s_dof];
//    }


}

static void mask1Dphi_func_jac_polar(const real_1d_array &x, real_1d_array &fi, real_2d_array &jac, void *ptr)
{
    //
    //
    fi[0] = 0;  
    // cout << "A[0][0] " << s_A_real_matrix[0][0] << endl;  
    // cout << "s_dof " << s_dof << endl;  

     //all entries of jacobian should be 0 unless explicitly set
     for(int jj= 0; jj < (s_dof*3)+1; ++jj)
     {   
        for(int kk= 0; kk < s_dof*2; ++kk) 
            {jac[jj][kk] = 0.0;             }
     }

    for(int jj= 0; jj < s_dof_tot_lyot; ++jj)
    {   double p_rr=0.0,p_ii=0.0, p_ri=0.0,p_ir=0.0,c_r=0.0, c_i=0.0;
        
        for(int kk= 0; kk < s_dof; ++kk)
        {   
            p_rr += s_A_real_matrix[jj][kk] * x[kk];
            p_ii += s_A_imag_matrix[jj][kk] * x[kk+s_dof];
            p_ri += s_A_real_matrix[jj][kk] * x[kk+s_dof];
            p_ir += s_A_imag_matrix[jj][kk] * x[kk];
        }
       
      
        c_r = -s_b_real_matrix[jj] + p_rr - p_ii;      
        c_i = -s_b_imag_matrix[jj] + p_ir + p_ri;

        //printf("p_rr %f,p_ii %f, p_ri %f,p_ir %f,c_r %f, c_i %f s_b_imag_matrix[jj] %f\n", p_rr,p_ii, p_ri,p_ir,c_r, c_i,s_b_imag_matrix[jj] ); fflush(stdout);

        double tot = sqrt(pow(c_r,2) + pow(c_i,2));
        //fi[0] += sqrt(pow(c_r,2) + pow(c_i,2));
        fi[0] += pow(c_r,2) + pow(c_i,2);
        for(int nn= 0; nn < s_dof; ++nn)
        { 
            //printf("jac[0][%i] %f,jac[0][nn+s_dof] %f \n", nn,jac[0][nn], jac[0][nn+s_dof] ); fflush(stdout);
            // jac[0][nn] += ((2)*s_A_real_matrix[jj][nn]*c_r + (-2)*s_A_imag_matrix[jj][nn]*c_i)*0.5*pow(tot,-0.5);
            // jac[0][nn+s_dof] += ((2)*s_A_imag_matrix[jj][nn]*c_r + (2)*s_A_real_matrix[jj][nn]*c_i)*0.5*pow(tot,-0.5);
            jac[0][nn] += ((2)*s_A_real_matrix[jj][nn]*c_r + (-2)*s_A_imag_matrix[jj][nn]*c_i);
            jac[0][nn+s_dof] += ((2)*s_A_imag_matrix[jj][nn]*c_r + (2)*s_A_real_matrix[jj][nn]*c_i);
        
        }
    }
    cout << "fi[0] " << fi[0] << endl;  

    for(long kk= 0; kk < s_dof; ++kk)
    {
        double sqrs = pow(x[kk],2) + pow(x[kk+s_dof],2);
        fi[kk+1] = sqrt(sqrs);
        jac[kk+1][kk] = pow(sqrs, -0.5)*x[kk];
        jac[kk+1][kk+s_dof] = pow(sqrs, -0.5)*x[kk+s_dof];
    }

    for(long kk= s_dof; kk < s_dof*3; ++kk)
    {
        fi[kk+1] = x[kk-s_dof];
        jac[kk+1][kk-s_dof] = 1.0;
    }



}

void mask::Assemble_Solve_Output_alglib_1D_phi(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val)
{
  printf("\nstart 1D_phi mask matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  eigIdx = eIdxIpt;

  for (long ii = 0; ii < matSize_mask; ++ ii) mat_mask_1Dphi[ii] = 0.0;
  for (long ii = 0; ii < dof_tot_lyot; ++ ii) rhs_mask_1Dphi[ii] = 0.0;

  long progressCnt = 0, progress = 0;
  printf("Matrix Assembly:\n");fflush(stdout);

  #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
  for (long inode = 0; inode < nodNum; ++ inode) {

    #pragma omp critical
    {
      long pgs = long(progressCnt*100/nodNum);
      if (pgs == progress) {
        printf("%i%% ", progress);fflush(stdout);
        ++ progress;
      }
      ++progressCnt;
    }
    
    long threadID = omp_get_thread_num();

    long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
    //std::cout << "Line 3920 in mask: rowdof = " << rowdof << std::endl;
    if (rowdof <  0) {printf("\n\nMask Design -- Lyot dof label error.\n\n");fflush(stdout);exit(1);}
    if (rowdof >= dof_tot_lyot) continue;
    
    std::vector<std::complex<double> >  jj_mat;

    nym::Vector<double,3> splxPil;         // simplex coordinate
    nym::Vector<double,2> splxSrc;         // simplex coordinate
    double                wtSrc, wtPil;    // weights
    nym::Vector<double,3> rFld,  rPil;     // field position vector
    double                rSrc;            // source position (k)
    std::vector<double>   jSfun,  jPfun;   // testing and basis functions
    double                jacSrc, jacPil;  // Jacobian
    std::vector<long>     coldofs(dim_node_1D), pildofs(dim_node);
    //long                  dof;

    //std::complex<double> eigenfunc = 0.0;

    rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

    for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

      jj_mat.assign(dim_node_1D,0.0);
      //long colIdx = maskColIdx;
      for (long jj=0; jj<dim_node_1D; ++jj) coldofs[jj] = (maskColIdx + jj) % num_mask;

      for (long jj=0; jj<nplb; ++jj) {

        splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
        lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
        wtSrc = plb.data(jj,1)*jacSrc;
        jSfun.resize(dim_node_1D);
        for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];

        // =============================================================
        // Calculate the kernal of integration
        std::complex<double> kernel = 0.0;
        for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
        
          long cIdx = pupil_faces[pIdx];
        
          for (long j=0; j<dim_node; ++j) {
            pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
            if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
          }
        
          for (long kk=0; kk<npqb; ++kk) {
        
            splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
            tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
            wtPil = pqb.data(kk,3)*0.5*jacPil;
            node_func_point(splxPil, dim_node, jPfun);
        
            std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);
        
            for (long nn=0; nn<dim_node; ++nn)
            {
              kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
            }
          }
        }
        // =============================================================

        for (long nn=0; nn<dim_node_1D; ++nn)
          jj_mat[nn] += jSfun[nn]*kernel*wtSrc;
      }

      for (long nn=0; nn<dim_node_1D; ++nn) {
        long coldof = coldofs[nn];
        if (coldof == -1) continue;
        mat_mask_1Dphi[rowdof*dof_tot_mask+coldof] += jj_mat[nn];
      }
    }

    if (nodes_pupil[inode].pupil) {
      if (dof_nodes_pupil[inode].dof) {
        long dof = dof_nodes_pupil[inode].dofIdx;
        rhs_mask_1Dphi[rowdof] = eig_Vec[dof*num_eig+eigIdx];
      }
      else {
        long n0   = dof_nodes_pupil[inode].vertices[0];
        long n1   = dof_nodes_pupil[inode].vertices[1];
        long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
        long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
        rhs_mask_1Dphi[rowdof] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
      }
    }

  }

  printf("\ntime for matrix assembly: %f.\n",omp_get_wtime()-t1);fflush(stdout);

  //Write_1D_phi_mat_vec(pupilDirName, dof_tot_lyot, dof_tot_mask, mat_mask_1Dk, rhs_mask_1Dk);

  // =========================================

  long charge_repeat;
  std::vector<std::vector<std::complex<double> > > sln_array;
  std::vector<std::vector<double> > sln_array_amp, sln_array_pha;

  if (param->mask_opt_bounded == 0)
  {
    /* 
    t1 = omp_get_wtime();
 
    std::complex<double> *mat_temp; mat_temp = new std::complex<double>[matSize_mask];
    std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_lyot];
    for (long ii = 0; ii < matSize_mask;  ++ ii) mat_temp[ii] = mat_mask_1Dphi[ii];
    for (long ii = 0; ii < dof_tot_lyot;  ++ ii) vec_temp[ii] = rhs_mask_1Dphi[ii];

    printf("\n\n=============================================\n");fflush(stdout);
    printf("\nstart least square solution...\n");fflush(stdout);
 
    double rcond = std::pow(10,-ls_rcond);
    printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);

    long rank = ls.z_least_square(ls_method, rcond, dof_tot_lyot, dof_tot_mask, (std::complex<double> *)mat_temp, (std::complex<double> *)vec_temp);
 
    double res = 0.0;
    if (dof_tot_lyot>=dof_tot_mask) {
      for (long ii = 0;            ii < dof_tot_mask; ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
      for (long ii = dof_tot_mask; ii < dof_tot_lyot; ++ii) { res += std::norm(vec_temp[ii]); vec_temp[ii] = 0.0; }
    }
    else {
      for (long ii = 0;            ii < dof_tot_lyot; ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = vec_temp[ii];
      for (long ii = dof_tot_lyot; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[eIdxIpt*dof_tot_mask+ii] = 0.0;
    }

    charge_repeat = 1;
    sln_array.resize(1); sln_array[0].resize(dof_tot_mask);
    for (long ii = 0; ii < dof_tot_mask; ++ii) sln_array[0][ii] = sln_mask_1Dphi[ii];
 
    double resd = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_mask_1Dphi);

    Write_1D_phi(pupilDirName, 0, rank, resd);
 
    delete [] mat_temp;
    delete [] vec_temp;
 
    printf("\n\nLeast square residual is %g.\n", res);fflush(stdout);
    printf("\n\nLeast square problem solved.\n" );fflush(stdout);
    printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
    */
 
    {
      std::complex<double> *mat_temp; mat_temp = new std::complex<double>[matSize_mask];
      std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_lyot];
 
      delete [] sln_mask_1Dphi;
      ld_mask = 16;
      sln_mask_1Dphi = new std::complex<double>[dof_tot_mask*ld_mask];

      charge_repeat = ld_mask;
      sln_array.resize(ld_mask);
      for (int idx = 0; idx < ld_mask; ++idx) sln_array[idx].resize(dof_tot_mask);
 
      std::vector<long>   rank; rank.resize(ld_mask);
      std::vector<double> resd; resd.resize(ld_mask);
 
      for (int idx = 1; idx <= ld_mask; ++idx) {
 
        for (long ii = 0; ii < matSize_mask; ++ ii) mat_temp[ii] = mat_mask_1Dphi[ii];
        for (long ii = 0; ii < dof_tot_lyot; ++ ii) vec_temp[ii] = rhs_mask_1Dphi[ii];
 
        printf("\n\n=============================================\n");fflush(stdout);
        printf("\nstart least square solution...\n");fflush(stdout);
 
        t1 = omp_get_wtime();
 
        double rcond = std::pow(10,-idx); //if (idx == 0) rcond =0.99;
        printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);
 
        lapack_solver ls;
        rank[idx-1] = ls.z_least_square(ls_method, rcond, dof_tot_lyot, dof_tot_mask, (std::complex<double> *)mat_temp, (std::complex<double> *)vec_temp);
 
        double res = 0.0;
        if (dof_tot_lyot>=dof_tot_mask) {
          for (long ii = 0;            ii < dof_tot_mask; ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
          for (long ii = dof_tot_mask; ii < dof_tot_lyot; ++ii) { res += std::norm(vec_temp[ii]); vec_temp[ii] = 0.0; }
        }
        else {
          for (long ii = 0;            ii < dof_tot_lyot; ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = vec_temp[ii];
          for (long ii = dof_tot_lyot; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[(idx-1)*dof_tot_mask+ii] = 0.0;
        }
 
        for (long jj = 0; jj < dof_tot_mask;  ++ jj) sln_array[idx-1][jj] = sln_mask_1Dphi[(idx-1)*dof_tot_mask+jj];

        resd[idx-1] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_array[idx-1].data());
        //resd[idx-1] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, vec_temp);
 
        printf("\n\nLeast square residual is %g.\n", res);fflush(stdout);
        printf("\n\nLeast square problem solved.\n" );fflush(stdout);
        printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
 
      }
 
      Write_1D_phi_all(pupilDirName, ld_mask, rank.data(), resd.data());
 
      delete [] mat_temp;
      delete [] vec_temp;
    }
  }

  else
  {
    bool polar = false; 
    delete [] sln_mask_1Dphi;
    sln_mask_1Dphi = new std::complex<double>[dof_tot_mask];
    vortex_sln_mask_1Dphi = new std::complex<double>[dof_tot_mask];
    vortex_sln_mask_dis_1Dphi = new std::complex<double>[dof_tot_mask];
    sln_mask_bow_1Dphi = new std::complex<double>[dof_tot_mask];

    lapack_solver ls;

    printf("\n==========================================================\n");fflush(stdout);
    printf("\nResidual calculated using a flat-top FPM: \n");fflush(stdout);
    for (long jj = 0; jj < dof_tot_mask;  ++ jj) sln_mask_1Dphi[jj] = 1.0;
    for (long ii = 0; ii < matSize_mask; ++ ii) 
    {if (std::real(mat_mask_1Dphi[ii]) > 1000 || std::imag(mat_mask_1Dphi[ii]) > 1000)  std::cout << "Abnormal A: " << mat_mask_1Dphi[ii]  << " At index: " << ii << std::endl;}

    ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_mask_1Dphi);
    printf("\n\n==========================================================\n");fflush(stdout);

    // if (param->mask_charge == 0) charge_repeat = 1; //6 // calculate charge number from 1 to 6
    // else                         charge_repeat = param->mask_charge ;

    charge_repeat = 1; //6 // calculate charge number from 1 to 6
    
 
    sln_array.resize(charge_repeat);
    sln_array_amp.resize(charge_repeat);
    sln_array_pha.resize(charge_repeat);
    for (int idx = 0; idx < charge_repeat; ++idx) sln_array[idx].resize(dof_tot_mask);
    for (int idx = 0; idx < charge_repeat; ++idx) sln_array_amp[idx].resize(dof_tot_mask);
    for (int idx = 0; idx < charge_repeat; ++idx) sln_array_pha[idx].resize(dof_tot_mask);

    std::vector<double> res_array,res_array_vortex; res_array.resize(charge_repeat); res_array_vortex.resize(charge_repeat);

    // solve the bounded problem
   
    
    
      t1 = omp_get_wtime();
     
      printf("\n==========================================================\n");fflush(stdout);
      printf("\nCharge Index: %i\n", 1);fflush(stdout);

      int idx = 0;
      long charge;
      //if (charge_repeat == 1) charge = param->mask_charge;
      //else                    charge = idx+1;
      charge = param->mask_charge;
      long dof = dof_tot_mask/charge;
      //long slice  = dof/charge;

       std::complex<double> *mat_temC; mat_temC = new std::complex<double>[dof_tot_lyot*dof];
      for (long ii = 0; ii < dof_tot_lyot*dof; ++ii) mat_temC[ii] = 0.0;
      for (long ii = 0; ii < dof_tot_lyot;  ++ ii) {   // row
        for (long kk = 0; kk < charge; ++kk) {
          for (long jj = 0; jj < dof;  ++ jj) { // col
            mat_temC[jj*dof_tot_lyot+ii] += mat_mask_1Dphi[ii*dof_tot_mask+kk*dof+jj]; // row-major to col-major
          }
        }
      }
     
      std::vector<std::complex<double> > colSum; colSum.assign(dof,0.0);
      for (long jj = 0; jj < dof;  ++ jj) { // col
        for (long ii = 0; ii < dof_tot_lyot;  ++ ii) {   // row
          colSum[jj] += mat_temC[jj*dof_tot_lyot+ii];
        }
      }
     
      double               *sln_mask_1D_amp = new double[dof];
      std::complex<double> *sln_mask_1D_pha = new std::complex<double>[dof];
     
      for (long jj = 0; jj < dof;  ++ jj)
        sln_mask_1D_pha[jj] = std::conj(colSum[jj])/std::abs(colSum[jj]);
     
      double *mat_temp; mat_temp = new double[dof_tot_lyot*dof];
      //double *mat_tem2; mat_tem2 = new double[dof_tot_lyot*dof];
      double *vec_temp; vec_temp = new double[dof_tot_lyot];
      double *vec_tem2; vec_tem2 = new double[dof_tot_lyot];
     
      double *sln_bond; sln_bond = new double[2*dof];
      double *w;               w = new double[dof];
      long   *index;       index = new long[dof];
      double  rnorm;
      long    nsetp, ierr;

      A_real_matrix.setlength(0,0);
      A_imag_matrix.setlength(0,0);
  

      A_real_matrix.setlength(dof_tot_lyot,dof);
      A_imag_matrix.setlength(dof_tot_lyot,dof);
  
      b_real_matrix.setlength(dof_tot_lyot);
      b_imag_matrix.setlength(dof_tot_lyot); 
     
      // a
      for (long jj = 0; jj < dof;  ++ jj) { // col
        for (long ii = 0; ii < dof_tot_lyot;  ++ ii) {   // row
          //mat_temp[jj*dof_tot_lyot+ii] = std::real(mat_temC[jj*dof_tot_lyot+ii] * sln_mask_1D_pha[jj]);
          A_real_matrix[ii][jj] = std::real(mat_mask_1Dphi[jj*dof_tot_lyot+ii] );
          A_imag_matrix[ii][jj] = std::imag(mat_mask_1Dphi[jj*dof_tot_lyot+ii]);
        // A_real_matrix[ii][jj] = std::real(mat_temC[jj*dof_tot_lyot+ii]);
        // A_imag_matrix[ii][jj] = std::imag(mat_temC[jj*dof_tot_lyot+ii]);   
    
    }
     }
   
      // b
      for (long ii = 0; ii < dof_tot_lyot; ++ ii) {
        //vec_temp[ii] = std::real(rhs_mask_1Dphi[ii]);
        //vec_tem2[ii] = std::real(rhs_mask_1Dphi[ii]);
        b_real_matrix[ii]=std::real(rhs_mask_1Dphi[ii] );
        b_imag_matrix[ii]=std::imag(rhs_mask_1Dphi[ii] );
      }

    //   for (long ii = 0; ii < dof_tot_lyot; ++ii)
    //   {    for (long kk = 0; kk < dof_tot_mask ; ++kk)
    //       {std::complex<double>  temp_mat = mat_temp_c[dof_tot_mask*ii + kk];
    //          A_real_matrix[ii][kk] = temp_mat.real();
    //          A_imag_matrix[ii][kk] = temp_mat.imag();
    //       //    printf("\nkk: %i ii:%i %f %f!\n", kk,ii, temp_mat.real(), temp_mat.imag());fflush(stdout);
    //       }
        
    //       std::complex<double>  temp_vec = vec_temp_c[ii];
    //       b_real_matrix[ii]=temp_vec.real();
    //       b_imag_matrix[ii]=temp_vec.imag();
    //       // printf("\nii: %i %f %f!\n", ii, temp_vec.real(), temp_vec.imag());fflush(stdout);
    //   } 

      s_dof = dof;
    s_dof_tot_lyot = dof_tot_lyot;
    s_A_real_matrix=A_real_matrix; s_A_imag_matrix=A_imag_matrix;
    s_b_real_matrix=b_real_matrix;  s_b_imag_matrix=b_imag_matrix;

    std::string fileName = "/home/laila/C_Sim/VTK_All_Planes/new_A_real_"+std::to_string(idx);
    ofstream outputFile(fileName.c_str());

    for (long ii = 0; ii < dof; ++ii)
    {
        for (long kk = 0; kk < dof_tot_lyot; ++kk)
        {
            outputFile << s_A_real_matrix[kk][ii] << ", ";
        }
        outputFile << endl;
    }

    outputFile.close();

    fileName = "/home/laila/C_Sim/VTK_All_Planes/new_A_imag_"+std::to_string(idx);
    ofstream outputFile2(fileName.c_str());
    for (long ii = 0; ii < dof; ++ii)
    {
        for (long kk = 0; kk < dof_tot_lyot; ++kk)
        {
            outputFile2 << s_A_imag_matrix[kk][ii] << ", ";
        }
        outputFile2 << endl;
    }

    outputFile.close();

    fileName = "/home/laila/C_Sim/VTK_All_Planes/new_b_real_"+std::to_string(idx);
    ofstream outputFile3(fileName.c_str());

    for (long ii = 0; ii < dof_tot_lyot; ++ii)
    {
        outputFile3 << s_b_real_matrix[ii] << endl;
    }

    outputFile3.close();

    fileName = "/home/laila/C_Sim/VTK_All_Planes/new_b_imag_"+std::to_string(idx);
    ofstream outputFile4(fileName.c_str());
    for (long ii = 0; ii < dof_tot_lyot; ++ii)
    {
        outputFile4 << s_b_imag_matrix[ii] << endl;
    }

    outputFile4.close();

    // x
    // for (long jj = 0; jj < dof; ++jj)
    // {
    //     sln_bond[jj*2  ]    = lower_bond;
    //     sln_bond[jj*2+1]    = upper_bond;
    //     sln_mask_1D_amp[jj] = 0.5; // initial value
    //   }

    real_1d_array nl, nu, scale;

    double epsx = 0.000001;
    ae_int_t maxits = 0;
    minnlcstate state;
    minnlcreport rep;
    real_1d_array x_results;
    

    if (polar == false)
    {
        x_total_matrix.setlength(dof * 2);
        nl.setlength(dof * 3 );
        nu.setlength(dof * 3 );
        scale.setlength(dof * 2);
        x_results.setlength(dof * 2);

        for (long ii = 0; ii < dof * 2; ++ii)
        {
            if (ii < dof)
                x_total_matrix(ii) = 0.5; // inital guess for real part
            else
                x_total_matrix(ii) = 0.5; // inital guess for imaginary part
            scale(ii) = 1.0;           // scaling factor
            x_results(ii) = -10.0;
        }



        for (long ii = 0; ii < dof ; ++ii)
        {
            if (param->ampl_hold)
                nl(ii) = 1.0; // lower bound, inclusive
            else
                nl(ii) = 0.0; // lower bound, inclusive
            nu(ii) = 1.0; // upper bound, inclusive
        }

        for (long ii = dof + 1; ii < dof * 3 ; ++ii)
            {
                nl(ii) = -1.0; // lower bound, inclusive
                nu(ii) = 1.0; // upper bound, inclusive
            }

        
        try
            {

                // for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
                //   sln_bond_c[jj*2  ] = lower_bond;
                //   sln_bond_c[jj*2+1] = upper_bond;
                //   sln_mask_1Dk_c[jj] = 0.5; // initial value
                // }

                printf("\nstart Bounded-Variable Least-Squares (BVLS) solution...\n");
                fflush(stdout);

                t1 = omp_get_wtime();

                minnlccreate(dof * 2, x_total_matrix, state);
                minnlcsetcond(state, epsx, maxits);
                minnlcsetscale(state, scale);
                minnlcsetstpmax(state, 10000);

                minnlcsetalgosqp(state);
                minnlcsetnlc2(state, nl, nu);

                // cout << "A[0][0] = " << s_A_real_matrix[0][0] << endl;
                alglib::minnlcoptimize(state, mask1Dphi_func_jac);
                minnlcresults(state, x_results, rep);

                std::cout << endl << "Termination type" << rep.terminationtype << endl;
                std::cout << endl << "Iterations" << rep.iterationscount << endl;

                printf("\n%s\n", x_results.tostring(2).c_str());
            }
            catch (alglib::ap_error alglib_exception)
            {
                printf("ALGLIB exception with message '%s'\n", alglib_exception.msg.c_str());
            }

        for (int kk = 0; kk < charge; ++kk)
        {

            //dof_tot_mask
            // if (x_results(1) != -10.0)
            // {
            //     if (param->force_phase)
            //     {
            //         if (kk < (charge / 2)) // else, do nothing
            //         {
            //             for (int jj = 0; jj < (slice * kk); ++jj)
            //             {
            //                 nl(jj) = x_results(jj);             // lower bound, inclusive
            //                 nu(jj) = x_results(jj);             // upper bound, inclusive
            //                 nl(jj + dof) = x_results(jj + dof); // lower bound, inclusive
            //                 nu(jj + dof) = x_results(jj + dof); // upper bound, inclusive
                            
            //                 nl(jj+0.5*dof) = -1.0*x_results(jj); // lower bound, inclusive
            //                 nu(jj+0.5*dof) = -1.0*x_results(jj); // upper bound, inclusive
            //                 nl(jj + 1.5*dof) = -1.0*x_results(jj + dof); // lower bound, inclusive
            //                 nu(jj + 1.5*dof) = -1.0*x_results(jj + dof); // upper bound, inclusive
            //             }
            //         }
            //     }
            //     else
            //     {
            //         for (int jj = 0; jj < (slice * kk); ++jj)
            //         {
            //             nl(jj) = x_results(jj);             // lower bound, inclusive
            //             nu(jj) = x_results(jj);             // upper bound, inclusive
            //             nl(jj + dof) = x_results(jj + dof); // lower bound, inclusive
            //             nu(jj + dof) = x_results(jj + dof); // upper bound, inclusive
            //         }
            //     }
            // }



            
        }
    }
    else //polar
    {
        x_total_matrix.setlength(dof * 2);
        nl.setlength(dof * 3 + 1);
        nu.setlength(dof * 3 + 1);
        scale.setlength(dof * 2);

        for (long ii = 0; ii < dof; ++ii)
        {
            x_total_matrix(ii) = 0.99; // inital guess
            x_total_matrix(ii+dof) = M_PI; // inital guess
            scale(ii) = 1.0;           // scaling factor
            scale(ii+dof) = 1.0;           // scaling factor
        }

        for (long ii = 0; ii < dof + 1; ++ii)
        {
            nl(ii) = 1.0; // lower bound, inclusive
            nu(ii) = 1.0; // upper bound, inclusive
        }

        for (long ii = dof + 1; ii < dof * 3 + 1; ++ii)
        {
            nl(ii) = 0.0; // lower bound, inclusive
            nu(ii) = 1.0; // upper bound, inclusive
        }

        double epsx = 0.000001;
        ae_int_t maxits = 0;
        minnlcstate state;
        minnlcreport rep;
        real_1d_array x_results;
        try
        {

            // for (long jj = 0; jj < dof_tot_mask;  ++ jj) {
            //   sln_bond_c[jj*2  ] = lower_bond;
            //   sln_bond_c[jj*2+1] = upper_bond;
            //   sln_mask_1Dk_c[jj] = 0.5; // initial value
            // }

            printf("\nstart Bounded-Variable Least-Squares (BVLS) solution...\n");
            fflush(stdout);

            t1 = omp_get_wtime();

            minnlccreate(dof * 2, x_total_matrix, state);
            minnlcsetcond(state, epsx, maxits);
            minnlcsetscale(state, scale);
            minnlcsetstpmax(state, 10000);

            minnlcsetalgosqp(state);
            minnlcsetnlc2(state, nl, nu);

            // cout << "A[0][0] = " << s_A_real_matrix[0][0] << endl;
            alglib::minnlcoptimize(state, mask1Dphi_func_jac);
            minnlcresults(state, x_results, rep);

            std::cout << endl
                      << rep.terminationtype << endl;

            printf("\n%s\n", x_results.tostring(2).c_str());
        }
        catch (alglib::ap_error alglib_exception)
        {
            printf("ALGLIB exception with message '%s'\n", alglib_exception.msg.c_str());
        }
    
    }

      printf("\nstart Bounded-Variable Least-Squares (BVLS) solution...\n");fflush(stdout);
     
      //bvls_(&dof_tot_lyot, &dof, mat_temp, vec_temp, sln_bond, sln_mask_1D_amp, &rnorm, &nsetp, w, index, &ierr);
      //bvls_report_(&dof_tot_lyot, &dof, mat_tem2, vec_tem2, sln_bond, sln_mask_1D_amp, &rnorm, &nsetp, w, index, &ierr);
      printf("\n----------------------------------------------------------\n");fflush(stdout);
      //bvls_summary_(&dof_tot_lyot, vec_tem2, &rnorm, &nsetp, &ierr);
      printf("\n----------------------------------------------------------");fflush(stdout);
     
      for (long jj = 0; jj < dof;  ++ jj) {
        //std::complex<double> tempSln = sln_mask_1D_amp[jj]*sln_mask_1D_pha[jj];
        //double test1, test2;
        //test1 = x_results[jj]; test2 = x_results[jj+dof];
        //cout << "real: " << test1 << " imag: " << test2 << "jj: " << jj << endl;
        std::complex<double> tempSln = std::complex<double>(x_results[jj],x_results[jj+dof]); 
        //tempSln = tempSln/sln_mask_1D_pha[jj];
        //cout << "sln_mask_1D_pha[jj] " << sln_mask_1D_pha[jj] << endl;
     
        //cout << "tempSln: " << tempSln << endl;
        for (long kk = 0; kk < charge; ++kk) {
          sln_mask_1Dphi[kk*dof+jj] = tempSln;
          //sln_array_amp[idx][kk*dof+jj] = sln_mask_1D_amp[jj];
         // sln_array_pha[idx][kk*dof+jj] = std::arg(sln_mask_1D_pha[jj]);
        }
      }
      for (long jj = 0; jj < dof_tot_mask;  ++ jj) sln_array[idx][jj] = sln_mask_1Dphi[jj];
     
      printf("\nResidual calculated using an optimized FPM: \n");fflush(stdout);
      res_array[idx] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_mask_1Dphi);
      //rank_dummy[idx] = 1.0;
      
      printf("\n\n----------------------------------------------------------\n");fflush(stdout);

      for (int kk = 0; kk < charge; ++kk)
        {    double inc = (2*M_PI)/dof;
            for (long jj = 0; jj < dof;  ++jj)  
            {   double curr_angle = inc*double(jj);
                vortex_sln_mask_1Dphi[dof*(kk)+jj] = std::complex<double>(cos(curr_angle), sin(curr_angle));
            }}

      printf("\nResidual calculated using an equivalent continuous vortex mask: \n");fflush(stdout);
      res_array_vortex[idx] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, vortex_sln_mask_1Dphi);
      
      printf("\n\n----------------------------------------------------------\n");fflush(stdout);

      
      for (int kk = 0; kk < charge; ++kk)
        {  double curr_angle;
            if (charge % 2 == 0) //even
                curr_angle = M_PI;
            else //odd
                curr_angle = 0;
            for (long jj = 0; jj < dof;  ++jj) 
            {vortex_sln_mask_dis_1Dphi[dof*(kk)+jj] = std::complex<double>(cos(curr_angle), sin(curr_angle));}
        }

      printf("\nResidual calculated using an equivalent discrete vortex mask: \n");fflush(stdout);
      res_array_vortex[idx] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, vortex_sln_mask_dis_1Dphi);
      //rank_dummy[idx] = 1.0;
      
       printf("\n\n----------------------------------------------------------\n");fflush(stdout);

    //    long inc = (2*M_PI)/dof_tot_mask;
    //   for (long jj = 0; jj < dof_tot_mask;  ++ jj) 
    //   { 
    //     long angle_deg = inc*0.5*(jj+1);
    //     angle_deg = fmod(angle_deg, 360.0); //halfway through the slice 
    // if (angle_deg < 0) angle_deg += 360.0;

    // // Return 0 if angle is in either excluded range
    // bool in_block_1 = (angle_deg >= 165.0 && angle_deg <= 195.0);
    // bool in_block_2 = (angle_deg >= 345.0 || angle_deg <= 15.0); // Wraparound handled here

    // if (in_block_1 || in_block_2) {
    //     sln_mask_bow_1Dphi[jj] = std::complex<double>(0, 0);
    // } else {
    //     sln_mask_bow_1Dphi[jj] = std::complex<double>(1, 0);
    // }}
            
        

    //   printf("\nResidual calculated using a bowtie mask: \n");fflush(stdout);
    //   res_array[idx] = ls.z_residual(dof_tot_lyot, dof_tot_mask, mat_mask_1Dphi, rhs_mask_1Dphi, sln_mask_bow_1Dphi);
      //rank_dummy[idx] = 1.0;
      

      printf("\n\n----------------------------------------------------------\n");fflush(stdout);
     
      printf("\nLeast square problem solved.\n" );fflush(stdout);
      printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
     
     
      delete [] mat_temC;
      delete [] sln_mask_1D_amp;
      delete [] sln_mask_1D_pha;
     
      delete [] mat_temp;
      delete [] vec_temp;
      //delete [] mat_tem2;
      delete [] vec_tem2;
      delete [] sln_bond;
      delete [] w;
      delete [] index;

    
    
    
    
    Write_1D_phi_charge(pupilDirName, charge_repeat, sln_array, res_array.data());
    //Write_1D_phi_charge(pupilDirName, charge_repeat, sln_array_amp, sln_array_pha, res_array.data());
    //std::cout << "Here1" <<endl;
  }


  // =========================================
  printf("\nstart pupil incident and scattered fields export...\n");fflush(stdout);

  t1 = omp_get_wtime();

  long expNum = 3; // Number of export quantities
  long charge = param->mask_charge;
  float ** fieldExp;
  fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) {
    fieldExp[ii] = new float [nodNum]; //scalar
    #pragma omp parallel for default(none) shared(ii, nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[ii][jj] = 0.0;
  }

  printf("\nexporting scatter result: \n");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      if (nodes_pupil[inode].res_out) {

        if (nodes_pupil[inode].pupil) {
          if (dof_nodes_pupil[inode].dof) {
            long dof = dof_nodes_pupil[inode].dofIdx;
            fieldExp[0][inode] = eig_Vec[dof*num_eig+eigIdx];
          }
          else {
            long n0   = dof_nodes_pupil[inode].vertices[0];
            long n1   = dof_nodes_pupil[inode].vertices[1];
            long dof0 = dof_nodes_pupil[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
            long dof1 = dof_nodes_pupil[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
            fieldExp[0][inode] = 0.5*(eig_Vec[dof0*num_eig+eigIdx]+eig_Vec[dof1*num_eig+eigIdx]);
          }
        }

        else { // a node outside the pupil plane

          nym::Vector<double,3> splxSrc;   // simplex coordinate
          nym::Vector<double,3> rFld,rSrc; // field position vector
          std::vector<double>   jSfun;     // basis functions
          double                jacSrc;    // Jacobian
          double                wtSrc;     // weights
          double                eigenfunc; // eigen function
          double                kernel;    // kernel of integration
          long                  dof;

          eigenfunc = 0.0;
          rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];

          for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

            long colIdx = pupil_faces[pupilRowIdx];

            for (long jj=0; jj<npqa; ++jj) {

              splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
              tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil,jacSrc);
              wtSrc = pqa.data(jj,3)*0.5*jacSrc;
              node_func_point(splxSrc, dim_node, jSfun);

              kernel = kernel_func(1,rFld,rSrc,K0);

              for (long nn=0; nn<dim_node; ++nn) {
                dof = dof_nodes_pupil[faces_pupil[colIdx].vertices[nn]].dofIdx;
                if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
                eigenfunc += jSfun[nn]*kernel*wtSrc*eig_Vec[dof*num_eig+eigIdx];
              }

            }

          }

          fieldExp[0][inode] = eigenfunc / eigValue;

        }

      }

      //else { // boundary nodes_pupil
      //  fieldExp[0][inode] = std::numeric_limits<double>::quiet_NaN();
      //}

    }

    // == Calculate Scatter ==

    delete [] sln_mask_1Dphi;
    sln_mask_1Dphi = new std::complex<double>[dof_tot_mask];

    std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_lyot];

    for (int idx = 0; idx < 1; ++idx) {

      printf("\n\nCharge Index: %i\n", idx+1);fflush(stdout);

      for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[ii] = sln_array[idx][ii];

      CBLAS_TRANSPOSE transa = CblasNoTrans;
      double alpha = 1.0, beta  = 0.0;
      // y := alpha*A*x + beta*y
      cblas_zgemv ( CblasRowMajor, transa, dof_tot_lyot, dof_tot_mask, &alpha, mat_mask_1Dphi, dof_tot_mask, sln_mask_1Dphi, 1, &beta, vec_temp, 1);
     
      for (long inode = 0; inode < nodNum; ++ inode) {
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
       // if (rowdof >= dof_tot_lyot) continue;
        fieldExp[idx+1][inode] = std::abs(vec_temp[rowdof]);
      }
     
      progressCnt = 0; progress = 0;
      #pragma omp parallel for default(none) shared(idx,std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
      for (long inode = 0; inode < nodNum; ++ inode) {
     
        #pragma omp critical
        {
          long pgs = long(progressCnt*100/nodNum);
          if (pgs == progress) {
            printf("%i%% ", progress);fflush(stdout);
            ++ progress;
          }
          ++progressCnt;
        }
     
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
        //if (rowdof < dof_tot_lyot) continue;
       
        long threadID = omp_get_thread_num();
       
        nym::Vector<double,3> splxPil;         // simplex coordinate
        nym::Vector<double,2> splxSrc;         // simplex coordinate
        double                wtSrc, wtPil;    // weights
        nym::Vector<double,3> rFld,  rPil;     // field position vector
        double                rSrc;            // source position (k)
        std::vector<double>   jSfun,  jPfun;   // testing and basis functions
        double                jacSrc, jacPil;  // Jacobian
        std::vector<long>     pildofs(dim_node);
        long                  dof;
     
        std::complex<double> eigenfunc = 0.0;
     
        rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];
     
        for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {
     
          for (long jj=0; jj<nplb; ++jj) {
     
            splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
            lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
            wtSrc = plb.data(jj,1)*jacSrc;
            jSfun.resize(dim_node_1D);
            for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];
     
            // =============================================================
            // Calculate the kernal of integration
            std::complex<double> kernel = 0.0;
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
              long cIdx = pupil_faces[pIdx];
            
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
            
              for (long kk=0; kk<npqb; ++kk) {
            
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
            
                std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);
            
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
            // =============================================================
     
            for (long nn=0; nn<dim_node_1D; ++nn) {
              dof =  (maskColIdx + nn) % num_mask;
              if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
              eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dphi[dof];
            }
          }
        }
     
        fieldExp[idx+1][inode] = std::abs(eigenfunc);
        fieldExp[idx+2][inode] = fieldExp[idx][inode] - fieldExp[idx+1][inode];
      }
     
    }



    delete [] vec_temp;


    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Scatter"); export_names[0] = export_name_strings[0].c_str();
    // for (long jj = 0; jj < charge_repeat; ++ jj) {
 
    //   long idx;
    //   if (charge_repeat == 1) idx = param->mask_charge;
    //   else                    idx = jj + 1;
 
    //   export_name_strings[jj+1] = ("Scatter_" + std::to_string(idx));
    //   export_names[jj+1] = export_name_strings[jj+1].c_str();
    // }
    export_name_strings[1] = ("Incident" );
    export_names[1] = export_name_strings[1].c_str();

    export_name_strings[2] = ("Total" );
    export_names[2] = export_name_strings[2].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    //std::stringstream i_ss;
    //i_ss << iterCnt;
    //std::string i_str(i_ss.str());

    std::string fileName = maskDirName + "/MaskDesign_phi_Scattered_" + f_str; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_pupil, nodNum,
                                  faces_pupil, triNum, export_names.data(), fieldExp, expNum);
  

  printf("\n\neigen-values, incident, and scattered fields exported.\n");fflush(stdout);
  printf("\ntime for scatter export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
  

  // == Calculate Scatter for Vortex Mask==
std::vector< const char* > export_names_v;
    std::vector< std::string > export_name_strings_v;
    std::stringstream f_ss_v;
    std::string fileName_v;

 if(0){  //(charge != 1)
    delete [] sln_mask_1Dphi;
    sln_mask_1Dphi = new std::complex<double>[dof_tot_mask];

    std::complex<double> *vec_temp_vortex; vec_temp_vortex = new std::complex<double>[dof_tot_lyot];

    for (int idx = 0; idx < 1; ++idx) {

      printf("\n\nCharge Index: %i\n", idx+1);fflush(stdout);

      for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[ii] = vortex_sln_mask_1Dphi[ii];

      CBLAS_TRANSPOSE transa = CblasNoTrans;
      double alpha = 1.0, beta  = 0.0;
      // y := alpha*A*x + beta*y
      cblas_zgemv ( CblasRowMajor, transa, dof_tot_lyot, dof_tot_mask, &alpha, mat_mask_1Dphi, dof_tot_mask, sln_mask_1Dphi, 1, &beta, vec_temp_vortex, 1);
     
      for (long inode = 0; inode < nodNum; ++ inode) {
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
       // if (rowdof >= dof_tot_lyot) continue;
        fieldExp[idx+1][inode] = std::abs(vec_temp_vortex[rowdof]);
      }
     
      progressCnt = 0; progress = 0;
      #pragma omp parallel for default(none) shared(idx,std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
      for (long inode = 0; inode < nodNum; ++ inode) {
     
        #pragma omp critical
        {
          long pgs = long(progressCnt*100/nodNum);
          if (pgs == progress) {
            printf("%i%% ", progress);fflush(stdout);
            ++ progress;
          }
          ++progressCnt;
        }
     
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
        if (rowdof < dof_tot_lyot) continue;
       
        long threadID = omp_get_thread_num();
       
        nym::Vector<double,3> splxPil;         // simplex coordinate
        nym::Vector<double,2> splxSrc;         // simplex coordinate
        double                wtSrc, wtPil;    // weights
        nym::Vector<double,3> rFld,  rPil;     // field position vector
        double                rSrc;            // source position (k)
        std::vector<double>   jSfun,  jPfun;   // testing and basis functions
        double                jacSrc, jacPil;  // Jacobian
        std::vector<long>     pildofs(dim_node);
        long                  dof;
     
        std::complex<double> eigenfunc = 0.0;
     
        rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];
     
        for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {
     
          for (long jj=0; jj<nplb; ++jj) {
     
            splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
            lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
            wtSrc = plb.data(jj,1)*jacSrc;
            jSfun.resize(dim_node_1D);
            for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];
     
            // =============================================================
            // Calculate the kernal of integration
            std::complex<double> kernel = 0.0;
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
              long cIdx = pupil_faces[pIdx];
            
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
            
              for (long kk=0; kk<npqb; ++kk) {
            
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
            
                std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);
            
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
            // =============================================================
     
            for (long nn=0; nn<dim_node_1D; ++nn) {
              dof =  (maskColIdx + nn) % num_mask;
              if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
              eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dphi[dof];
            }
          }
        }
     
        fieldExp[idx+1][inode] = std::abs(eigenfunc);
        fieldExp[idx+2][inode] = fieldExp[idx][inode] - fieldExp[idx+1][inode];
      }
     
    }

    delete [] vec_temp_vortex;


    
    export_names_v.resize(expNum);
    export_name_strings_v.resize(expNum);
    export_name_strings_v[0] = ("Scatter"); export_names_v[0] = export_name_strings_v[0].c_str();
    // for (long jj = 0; jj < charge_repeat; ++ jj) {
 
    //   long idx;
    //   if (charge_repeat == 1) idx = param->mask_charge;
    //   else                    idx = jj + 1;
 
    //   export_name_strings_v[jj+1] = ("Scatter_" + std::to_string(idx));
    //   export_names_v[jj+1] = export_name_strings_v[jj+1].c_str();
    // }
    export_name_strings_v[1] = ("Incident" );
    export_names_v[1] = export_name_strings_v[1].c_str();

    export_name_strings_v[2] = ("Total" );
    export_names_v[2] = export_name_strings_v[2].c_str();

    
    f_ss_v << charge; // starts from 1
    std::string f_str_v(f_ss_v.str());

    //std::stringstream i_ss;
    //i_ss << iterCnt;
    //std::string i_str(i_ss.str());

    fileName_v = maskDirName + "/MaskDesign_Vortex_Continuous_Scattered_Charge_" + f_str_v; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName_v.c_str(), 1, nodes_pupil, nodNum,
                                  faces_pupil, triNum, export_names_v.data(), fieldExp, expNum);
  
 
   // == Calculate Scatter for Discrete Vortex Mask==

    delete [] sln_mask_1Dphi;
    sln_mask_1Dphi = new std::complex<double>[dof_tot_mask];

    //delete [] vec_temp_vortex;
    std::complex<double> *vec_temp_vortex_dis; 
    vec_temp_vortex_dis = new std::complex<double>[dof_tot_lyot];

    for (int idx = 0; idx < 1; ++idx) {

      printf("\n\nCharge Index: %i\n", idx+1);fflush(stdout);

      for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[ii] = vortex_sln_mask_dis_1Dphi[ii];

      CBLAS_TRANSPOSE transa = CblasNoTrans;
      double alpha = 1.0, beta  = 0.0;
      // y := alpha*A*x + beta*y
      cblas_zgemv ( CblasRowMajor, transa, dof_tot_lyot, dof_tot_mask, &alpha, mat_mask_1Dphi, dof_tot_mask, sln_mask_1Dphi, 1, &beta, vec_temp_vortex_dis, 1);
     
      for (long inode = 0; inode < nodNum; ++ inode) {
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
       // if (rowdof >= dof_tot_lyot) continue;
        fieldExp[idx+1][inode] = std::abs(vec_temp_vortex_dis[rowdof]);
      }
     
      progressCnt = 0; progress = 0;
      #pragma omp parallel for default(none) shared(idx,std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
      for (long inode = 0; inode < nodNum; ++ inode) {
     
        #pragma omp critical
        {
          long pgs = long(progressCnt*100/nodNum);
          if (pgs == progress) {
            printf("%i%% ", progress);fflush(stdout);
            ++ progress;
          }
          ++progressCnt;
        }
     
        long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
        if (rowdof < dof_tot_lyot) continue;
       
        long threadID = omp_get_thread_num();
       
        nym::Vector<double,3> splxPil;         // simplex coordinate
        nym::Vector<double,2> splxSrc;         // simplex coordinate
        double                wtSrc, wtPil;    // weights
        nym::Vector<double,3> rFld,  rPil;     // field position vector
        double                rSrc;            // source position (k)
        std::vector<double>   jSfun,  jPfun;   // testing and basis functions
        double                jacSrc, jacPil;  // Jacobian
        std::vector<long>     pildofs(dim_node);
        long                  dof;
     
        std::complex<double> eigenfunc = 0.0;
     
        rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];
     
        for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {
     
          for (long jj=0; jj<nplb; ++jj) {
     
            splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
            lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
            wtSrc = plb.data(jj,1)*jacSrc;
            jSfun.resize(dim_node_1D);
            for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];
     
            // =============================================================
            // Calculate the kernal of integration
            std::complex<double> kernel = 0.0;
            for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
              long cIdx = pupil_faces[pIdx];
            
              for (long j=0; j<dim_node; ++j) {
                pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
                if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
              }
            
              for (long kk=0; kk<npqb; ++kk) {
            
                splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
                tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
                wtPil = pqb.data(kk,3)*0.5*jacPil;
                node_func_point(splxPil, dim_node, jPfun);
            
                std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);
            
                for (long nn=0; nn<dim_node; ++nn)
                {
                  kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
                }
              }
            }
            // =============================================================
     
            for (long nn=0; nn<dim_node_1D; ++nn) {
              dof =  (maskColIdx + nn) % num_mask;
              if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
              eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dphi[dof];
            }
          }
        }
     
        fieldExp[idx+1][inode] = std::abs(eigenfunc);
        fieldExp[idx+2][inode] = fieldExp[idx][inode] - fieldExp[idx+1][inode];
      }
     
    }

    delete [] vec_temp_vortex_dis;


    //std::vector< const char* > export_names_v;
    //std::vector< std::string > export_name_strings_v;
    export_names_v.resize(expNum);
    export_name_strings_v.resize(expNum);
    export_name_strings_v[0] = ("Scatter"); export_names_v[0] = export_name_strings_v[0].c_str();
    // for (long jj = 0; jj < charge_repeat; ++ jj) {
 
    //   long idx;
    //   if (charge_repeat == 1) idx = param->mask_charge;
    //   else                    idx = jj + 1;
 
    //   export_name_strings_v[jj+1] = ("Scatter_" + std::to_string(idx));
    //   export_names_v[jj+1] = export_name_strings_v[jj+1].c_str();
    // }
   export_name_strings_v[1] = ("Incident" );
    export_names_v[1] = export_name_strings_v[1].c_str();

    export_name_strings_v[2] = ("Total" );
    export_names_v[2] = export_name_strings_v[2].c_str();

    //std::stringstream f_ss_v;
    //f_ss_v << num_eig-eigIdx; // starts from 1
    //std::string f_str_v(f_ss_v.str());

    //std::stringstream i_ss;
    //i_ss << iterCnt;
    //std::string i_str(i_ss.str());

    /*std::string */ fileName_v = maskDirName + "/MaskDesign_Vortex_Discrete_Scattered_Charge_" + f_str_v; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName_v.c_str(), 1, nodes_pupil, nodNum,
                                  faces_pupil, triNum, export_names_v.data(), fieldExp, expNum);
}
  // == Calculate Scatter for Bowtie Vortex Mask==

//     delete [] sln_mask_1Dphi;
//     sln_mask_1Dphi = new std::complex<double>[dof_tot_mask];

//     //delete [] vec_temp_vortex;
//     std::complex<double> *vec_temp_bow; 
//     vec_temp_bow = new std::complex<double>[dof_tot_lyot];

//     for (int idx = 0; idx < 1; ++idx) {

//       printf("\n\nCharge Index: %i\n", idx+1);fflush(stdout);

//       for (long ii = 0; ii < dof_tot_mask; ++ii) sln_mask_1Dphi[ii] = sln_mask_bow_1Dphi[ii];

//       CBLAS_TRANSPOSE transa = CblasNoTrans;
//       double alpha = 1.0, beta  = 0.0;
//       // y := alpha*A*x + beta*y
//       cblas_zgemv ( CblasRowMajor, transa, dof_tot_lyot, dof_tot_mask, &alpha, mat_mask_1Dphi, dof_tot_mask, sln_mask_1Dphi, 1, &beta, vec_temp_bow, 1);
     
//       for (long inode = 0; inode < nodNum; ++ inode) {
//         long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
//        // if (rowdof >= dof_tot_lyot) continue;
//         fieldExp[idx+1][inode] = std::abs(vec_temp_bow[rowdof]);
//       }
     
//       progressCnt = 0; progress = 0;
//       #pragma omp parallel for default(none) shared(idx,std::cout,stdout,nodNum,fieldExp,eigIdx,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
//       for (long inode = 0; inode < nodNum; ++ inode) {
     
//         #pragma omp critical
//         {
//           long pgs = long(progressCnt*100/nodNum);
//           if (pgs == progress) {
//             printf("%i%% ", progress);fflush(stdout);
//             ++ progress;
//           }
//           ++progressCnt;
//         }
     
//         long rowdof = dof_nodes_pupil[inode].lyotDofIdx;
//         if (rowdof < dof_tot_lyot) continue;
       
//         long threadID = omp_get_thread_num();
       
//         nym::Vector<double,3> splxPil;         // simplex coordinate
//         nym::Vector<double,2> splxSrc;         // simplex coordinate
//         double                wtSrc, wtPil;    // weights
//         nym::Vector<double,3> rFld,  rPil;     // field position vector
//         double                rSrc;            // source position (k)
//         std::vector<double>   jSfun,  jPfun;   // testing and basis functions
//         double                jacSrc, jacPil;  // Jacobian
//         std::vector<long>     pildofs(dim_node);
//         long                  dof;
     
//         std::complex<double> eigenfunc = 0.0;
     
//         rFld = nodes_pupil[inode].coords[0], nodes_pupil[inode].coords[1], nodes_pupil[inode].coords[2];
     
//         for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {
     
//           for (long jj=0; jj<nplb; ++jj) {
     
//             splxSrc = plb.data(jj,0), 1.0-plb.data(jj,0);
//             lin_trans_1D(splxSrc.data(),rSrc,mask_seg_len,maskColIdx,jacSrc);
//             wtSrc = plb.data(jj,1)*jacSrc;
//             jSfun.resize(dim_node_1D);
//             for (long i=0; i<dim_node_1D; ++i) jSfun[i] = splxSrc[i];
     
//             // =============================================================
//             // Calculate the kernal of integration
//             std::complex<double> kernel = 0.0;
//             for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
            
//               long cIdx = pupil_faces[pIdx];
            
//               for (long j=0; j<dim_node; ++j) {
//                 pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
//                 if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
//               }
            
//               for (long kk=0; kk<npqb; ++kk) {
            
//                 splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
//                 tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
//                 wtPil = pqb.data(kk,3)*0.5*jacPil;
//                 node_func_point(splxPil, dim_node, jPfun);
            
//                 std::complex<double> pilFunc = kernel_func_phi(rFld, rPil, K0, rSrc);
            
//                 for (long nn=0; nn<dim_node; ++nn)
//                 {
//                   kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*pilFunc*wtPil;
//                 }
//               }
//             }
//             // =============================================================
     
//             for (long nn=0; nn<dim_node_1D; ++nn) {
//               dof =  (maskColIdx + nn) % num_mask;
//               if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
//               eigenfunc += jSfun[nn]*kernel*wtSrc*sln_mask_1Dphi[dof];
//             }
//           }
//         }
     
//         fieldExp[idx+1][inode] = std::abs(eigenfunc);
//         fieldExp[idx+2][inode] = fieldExp[idx][inode] - fieldExp[idx+1][inode];
//       }
     
//     }

//     delete [] vec_temp_bow;


//     //std::vector< const char* > export_names_v;
//     //std::vector< std::string > export_name_strings_v;
//     export_names_v.resize(expNum);
//     export_name_strings_v.resize(expNum);
//     export_name_strings_v[0] = ("Incident"); export_names_v[0] = export_name_strings_v[0].c_str();
//     // for (long jj = 0; jj < charge_repeat; ++ jj) {
 
//     //   long idx;
//     //   if (charge_repeat == 1) idx = param->mask_charge;
//     //   else                    idx = jj + 1;
 
//     //   export_name_strings_v[jj+1] = ("Scatter_" + std::to_string(idx));
//     //   export_names_v[jj+1] = export_name_strings_v[jj+1].c_str();
//     // }
//    export_name_strings_v[1] = ("Scatter" );
//     export_names_v[1] = export_name_strings_v[1].c_str();

//     export_name_strings_v[2] = ("Total" );
//     export_names_v[2] = export_name_strings_v[2].c_str();

//     //std::stringstream f_ss_v;
//     //f_ss_v << num_eig-eigIdx; // starts from 1
//     //std::string f_str_v(f_ss_v.str());

//     //std::stringstream i_ss;
//     //i_ss << iterCnt;
//     //std::string i_str(i_ss.str());

//     /*std::string */ fileName_v = maskDirName + "/MaskDesign_Bowtie_Scattered"; // + "_iter_" + i_str;

//     vtkOut.XMLDensityOutHighOrder(true, fileName_v.c_str(), 1, nodes_pupil, nodNum,
//                                   faces_pupil, triNum, export_names_v.data(), fieldExp, expNum);
//                                 }

//   printf("\n\neigen-values, incident, and scattered fields exported.\n");fflush(stdout);
//   printf("\ntime for scatter export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}
}






void mask::Calculate_Throughput_1D_k(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val)
{
  // Check: are we considering a circular pupil and optimizing for the mask?
  // if not, don't continue
  if (param->pupil_opt != 1 || param->task_opt != 2) return;

  double t1 = omp_get_wtime();

  // Here we first assume phi_i = 0, since we start by considering circular pupil, phi_i doesn't matter
  double phi_i = 0;

  double alpha_i;
  double alpha_M = 60; // max value of alpha_i. This can be changed.
  int    alpha_cnt = 60;

  std::vector<double> Residual; Residual.resize(alpha_cnt+1);

  printf("\nstart residual calculation with 1D_k mask ...");fflush(stdout);
  printf("\n  %d incident angles are considered \n\n", alpha_cnt);fflush(stdout);

  eigIdx = eIdxIpt;
  double D = 2.0*param->pupil_radius;
  for (int inc = 0; inc <= alpha_cnt; ++inc) // Consider here (alpha_cnt + 1) different incident angles
  {
    double t2 = omp_get_wtime();

    alpha_i = inc * alpha_M / alpha_cnt;
    printf("\n  incident angle %d: %f\n    ",inc, alpha_i);fflush(stdout);

    std::vector<double> Res; Res.assign(maxNumThreads, 0.0);

    long progressCnt = 0, progress = 0;
    #pragma omp parallel for default(none) shared(std::cout,stdout,triNum,nodNum,eigIdx,ZJ,D,alpha_i,phi_i,Res,progressCnt,progress) schedule(guided) num_threads(maxNumThreads)
    for (long iTri = 0; iTri < triNum; ++ iTri) { // This is to loop through all triangles on Lyot plane
 
      #pragma omp critical
      {
        long pgs = long(progressCnt*100/nodNum);
        if (pgs == progress) {
          printf("%i%% ", progress);fflush(stdout);
          ++ progress;
        }
        ++progressCnt;
      }
      
      long threadID = omp_get_thread_num();
 
      face *tri = &(faces_pupil[iTri]);
      if (!tri->lyot) continue;  // This is not a lyot triangle

      nym::Vector<double,3> splxLyt, splxPil;       // simplex coordinate
      nym::Vector<double,2> splxMsk;                // simplex coordinate
      double                wtLyt, wtMsk, wtPil;    // weights
      nym::Vector<double,3> rLyt, rPil;             // position vector
      double                rMsk;                   // source position (k)
      std::vector<double>   jMfun,  jPfun;          // testing and basis functions
      double                jacLyt, jacMsk, jacPil; // Jacobian
      std::vector<long>     coldofs(dim_node_1D), pildofs(dim_node);
      
      // This is the coordinate of the center node on a Lyot triangle
      splxLyt = 1./3, 1./3, 1./3;
      tri_trans(splxLyt.data(),rLyt,*tri,nodes_pupil,jacLyt);
      wtLyt = 1.0*0.5*jacLyt; // center point, weight = 1.0

      std::complex<double> Psi_A = std::exp(ZJ*2.0*M_PI/D * alpha_i * (rLyt[0]*std::cos(phi_i)+rLyt[1]*std::sin(phi_i)));

      std::complex<double> integral = 0.0;

      for (long maskColIdx = 0; maskColIdx < num_mask; ++ maskColIdx) {

        for (long jj=0; jj<dim_node_1D; ++jj) coldofs[jj] = maskColIdx + jj;
     
        for (long jj=0; jj<nplb; ++jj) {
     
          splxMsk = plb.data(jj,0), 1.0-plb.data(jj,0);
          lin_trans_1D(splxMsk.data(),rMsk,mask_seg_len,maskColIdx,jacMsk);
          wtMsk = plb.data(jj,1)*jacMsk;
          jMfun.resize(dim_node_1D);
          for (long i=0; i<dim_node_1D; ++i) jMfun[i] = splxMsk[i];
     
          // =============================================================
          // Calculate the Hankel transform of pupil with incident exoplanet light
          // Integrate in pupil plane with a general shape
          std::complex<double> kernel = 0.0;
           if (param->pupil_opt == 1 && param->task_opt == 2) { // Circular Pupil
        //Need to refine this,current formulation doesn't take Psi_Ap into account
              double R = param->pupil_radius;
          double r = std::sqrt(rLyt(0)*rLyt(0)+rLyt(1)*rLyt(1)+rLyt(2)*rLyt(2));
          kernel = kernel_func(rMsk, r, R);
        }
        else { 
          for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
          
            long cIdx = pupil_faces[pIdx];
          
            for (long j=0; j<dim_node; ++j) {
              pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
              if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
            }
          
            for (long kk=0; kk<npqb; ++kk) {
          
              splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
              tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil,jacPil);
              wtPil = pqb.data(kk,3)*0.5*jacPil;
              node_func_point(splxPil, dim_node, jPfun);
          
              double pilFunc = kernel_func(0,rLyt,rPil,rMsk);
              std::complex<double> Psi_Ap = std::exp(ZJ*2.0*M_PI/D * alpha_i * (rPil[0]*std::cos(phi_i)+rPil[1]*std::sin(phi_i)));
          
              for (long nn=0; nn<dim_node; ++nn)
              {
                kernel += jPfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx] * pilFunc * Psi_Ap * wtPil;
              }
            }
          }
        }
          // =============================================================
     
          for (long nn=0; nn<dim_node_1D; ++nn) {
            long coldof = coldofs[nn];
            if (coldof == -1) continue;
            integral += jMfun[nn]*sln_mask_1Dk[coldof] * kernel * wtMsk;
          }
        }
      }

      Res[threadID] += std::norm(Psi_A - integral) * wtLyt; // quadrature using only the center point of a triangle
    }

    double I = 0.0;
    for (int i = 0; i < maxNumThreads; ++i) I += Res[i];
    Residual[inc] = I;
    printf("\n    light residual = %e",I);fflush(stdout);
    printf("\n    time spent: %f.\n",omp_get_wtime()-t2);fflush(stdout);
  }
  printf("\n\ntotal time for calculating residual: %f.\n",omp_get_wtime()-t1);fflush(stdout);

  printf("\nstart residual export...\n");fflush(stdout);

  std::string fileName = pupilDirName + "/Residual.m";

  ofstream outputFile(fileName.c_str());

  outputFile << "alpha_i = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc) outputFile << inc * alpha_M / alpha_cnt << "\t";
  outputFile << "\n];" << std::endl;

  outputFile << "residual = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc) outputFile << Residual[inc] << "\t";
  outputFile << "];" << std::endl;

  double rM = Residual[0];
  for (int inc = 1; inc <= alpha_cnt; ++inc)
  {
     if (rM < Residual[inc]) rM = Residual[inc];
  }
  for (int inc = 0; inc <= alpha_cnt; ++inc) Residual[inc] /= rM;

  outputFile << "residual_normalized = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc) outputFile << Residual[inc] << "\t";
  outputFile << "];" << std::endl;

  outputFile << "residual_dB = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc) outputFile << 10.0*std::log10(Residual[inc]) << "\t";
  outputFile << "];" << std::endl;

  outputFile.close();

  printf("\nresidual exported.\n");fflush(stdout);
}

void mask::Optimize_Throughput_1D_k(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val)
{
    //populate Throughput Container
    auto ctx = std::make_shared<ThroughputContainer>();

    ctx->dof_tot_mask = dof_tot_mask;
  ctx->num_mask = num_mask;

  ctx->triNum = triNum;        // total triangles in faces_pupil (Lyot mesh container)
  ctx->num_pupil = num_pupil;     // number of pupil faces used for general pupil integration

  // Physical params
  ctx->pupil_radius = param->pupil_radius;  // R
  ctx->D = 2.0 * param->pupil_radius;             // diameter

  // If you need eig_Vec in general pupil path
  const double* eig_Vec = nullptr; // or std::complex<double>* if applicable
  ctx->num_eig = num_eig;
  ctx->eigIdx = eIdxIpt; // fixed per evaluation if you keep it that way

// fill ctx fields

ctx->maskCache = buildMaskCache( num_mask,
    4,
    mask_seg_len,
     plb,
    param->pupil_radius,
    1);
ctx->lyotCache = buildLyotCache(triNum,
    faces_pupil,
    nodes_pupil,
    0.0);
ctx->alphas = {0.25, 0.5, 1.25, 1.75, 2.5};



  clock_t t_ini, t_fin;

  Problem   * problem   ; // The problem to solve
  Algorithm * algorithm ; // The algorithm to use
  Operator  * crossover ; // Crossover operator
  Operator  * selection ; // Selection operator

  map<string, void *> parameters;
 

    problem = new kdirproblem(ctx);
  algorithm = new GDE3(problem);

  // Algorithm parameters
  int populationSizeValue = 100;
  int maxIterationsValue = 250;
  algorithm->setInputParameter("populationSize",&populationSizeValue);
  algorithm->setInputParameter("maxIterations",&maxIterationsValue);

  // Crossover operator
  double crParameter = 0.5;
  double fParameter  = 0.5;
  parameters["CR"] =  &crParameter;
  parameters["F"] = &fParameter;
  crossover = new DifferentialEvolutionCrossover(parameters);

  // Selection operator
  parameters.clear();
  selection = new DifferentialEvolutionSelection(parameters) ;

  // Add the operators to the algorithm
  algorithm->addOperator("crossover",crossover);
  algorithm->addOperator("selection",selection);

  // Add the indicator object to the algorithm
  //algorithm->setInputParameter("indicators", indicators) ;

  // Execute the Algorithm
  t_ini = clock();
  SolutionSet * population = algorithm->execute();
  t_fin = clock();
  double secs = (double) (t_fin - t_ini);
  secs = secs / CLOCKS_PER_SEC;

  // Result messages
  cout << "Total execution time: " << secs << "s" << endl;
  cout << "Variables values have been written to file VAR" << endl;
  population->printVariablesToFile("VAR");
  cout << "Objectives values have been written to file FUN" << endl;
  population->printObjectivesToFile("FUN");

  delete selection;
  delete crossover;
  delete population;
  delete algorithm;
}


void mask::Pupil_to_Mask(std::string pupilDirName, std::vector<double> &eig_Val)
{
  printf("\nstart Fourier transform of the pupil function...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  long nodNum = nodes_mask.size();

  long expNum = 1; // Number of export quantities
  float ** fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) fieldExp[ii] = new float [nodNum];

  printf("\nexporting mask plane image: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    #pragma omp parallel for default(none) shared(nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[0][jj] = 0.0;

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,ZJ,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      nym::Vector<double,3> splxSrc;    // simplex coordinate
      double                wtSrc;      // weights
      nym::Vector<double,3> rFld, rSrc; // position vector
      std::vector<double>   jSfun;      // testing and basis functions
      double                jacSrc;     // Jacobian
      std::vector<long>     pildofs(dim_node);

      rFld = nodes_mask[inode].coords[0], nodes_mask[inode].coords[1], nodes_mask[inode].coords[2];

      std::complex<double> fourier = 0.0;
      for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {

        long cIdx = pupil_faces[pIdx];

        for (long j=0; j<dim_node; ++j) {
          pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
          if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
        }

        for (long jj=0; jj<npqc; ++jj) {

          splxSrc = pqc.data(jj,0), pqc.data(jj,1), pqc.data(jj,2);
          tri_trans(splxSrc.data(),rSrc,faces_pupil[cIdx],nodes_pupil,jacSrc);
          wtSrc = pqc.data(jj,3)*0.5*jacSrc;
          node_func_point(splxSrc, dim_node, jSfun);

          for (long nn=0; nn<dim_node; ++nn)
          {
            fourier += jSfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*std::exp(-ZJ*dot(rFld,rSrc))*wtSrc;
          }
        }
      }

      //fieldExp[0][inode] = std::norm(fourier);
      fieldExp[0][inode] = std::abs(fourier);

      if (dof_nodes_mask_eval[inode].dof) {
        long dof_idx = dof_nodes_mask_eval[inode].dofIdx;
        sln_mask_eval[dof_idx*num_eig+eigIdx] = fourier;
      }

    }

    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Image"); export_names[0] = export_name_strings[0].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    std::string fileName = pupilDirName + "/Image_" + f_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_mask.data(), nodes_mask.size(),
                                  faces_mask.data(), faces_mask.size(), export_names.data(), fieldExp, expNum);

  }

  printf("\n\ntime for exporting mask plane image: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}


void mask::Finalize()
{
  if      (mask_dim == 0) // 1.5-D mask problem in k
  {
    delete [] mat_mask_1Dk;
    delete [] rhs_mask_1Dk;
    delete [] sln_mask_1Dk;
  }
  else if (mask_dim == 1) // 1.5-D mask problem in phi
  {
  }
  else if (mask_dim == 2) // 2-D mask problem
  {
    delete [] mat_mask;
    delete [] rhs_mask;
    delete [] sln_mask;
  }
}

/*
std::complex<double> *mat_temp; mat_temp = new std::complex<double>[matSize_mask];
std::complex<double> *vec_temp; vec_temp = new std::complex<double>[dof_tot_pupil];

for (int idx = 1; idx <= 16; ++idx) {

  for (long ii = 0; ii < matSize_mask; ++ ii) mat_temp[ii] = mat_mask[ii];
  for (long ii = 0; ii < dof_tot_pupil;      ++ ii) vec_temp[ii] = sln_mask[ii];

  printf("\nstart least square solution...\n");fflush(stdout);

  t1 = omp_get_wtime();

  double rcond = std::pow(10,-idx);
  printf("\n\n=============================================\n");fflush(stdout);
  printf("\n\n\trcond = %e.\n", rcond);fflush(stdout);

  lapack_solver ls;
  ls.least_square(ls_method, rcond, dof_tot_pupil, dof_tot_mask, (std::complex<double> *)mat_temp, (std::complex<double> *)vec_temp);

  printf("\n\nLeast square problem solved.\n" );fflush(stdout);
  printf("\ntime for least square solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);

  // VTK Output
  {
    printf("\nstart mask export...\n");fflush(stdout);

    t1 = omp_get_wtime();

    long triNum = faces_mask.size();
    long nodNum = nodes_mask.size();

    long expNum = 3; // Number of export quantities

    VtkIO vtkOut;

    float ** fieldExp;
    fieldExp = new float * [expNum];
    for (long ii = 0; ii < expNum; ++ ii) {
      fieldExp[ii] = new float [nodNum]; //scalar
      #pragma omp parallel for default(none) shared(ii, nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
      for (long jj = 0; jj < nodNum; ++ jj) fieldExp[ii][jj] = 0.0;
    }

    printf("\nexporting least square result: ");fflush(stdout);

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,nodes_mask,faces_mask,mask_faces,num_mask,dof_tot_mask,dof_nodes_mask,fieldExp,vec_temp) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      if (dof_nodes_mask[inode].dof) {
        long dof = dof_nodes_mask[inode].dofIdx;
        fieldExp[0][inode] = std::real(vec_temp[dof]);
        fieldExp[1][inode] = std::imag(vec_temp[dof]);
        fieldExp[2][inode] = std::abs(vec_temp[dof]);
      }
      else {
        long n0   = dof_nodes_mask[inode].vertices[0];
        long n1   = dof_nodes_mask[inode].vertices[1];
        long dof0 = dof_nodes_mask[n0].dofIdx; if (dof0<0) {printf("\n\nend node 0 error.\n\n");fflush(stdout);exit(1);}
        long dof1 = dof_nodes_mask[n1].dofIdx; if (dof1<0) {printf("\n\nend node 1 error.\n\n");fflush(stdout);exit(1);}
        fieldExp[0][inode] = 0.5*std::real(vec_temp[dof0]+vec_temp[dof1]);
        fieldExp[1][inode] = 0.5*std::imag(vec_temp[dof0]+vec_temp[dof1]);
        fieldExp[2][inode] = 0.5*std::abs (vec_temp[dof0]+vec_temp[dof1]);
      }

    }

    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("MaskFunction_real"); export_names[0] = export_name_strings[0].c_str();
    export_name_strings[1] = ("MaskFunction_imag"); export_names[1] = export_name_strings[1].c_str();
    export_name_strings[2] = ("MaskFunction_abs");  export_names[2] = export_name_strings[2].c_str();

    std::stringstream f_ss;
    f_ss << idx; // starts from 1
    std::string f_str(f_ss.str());

    std::string fileName = maskDirName + "/Mask" + f_str;

    vtkOut.XMLDensityOutHighOrder(false, fileName.c_str(), 0.0, nodes_mask, faces_mask, export_names.data(), fieldExp, expNum);

    printf("\nmask function exported.\n");fflush(stdout);
    printf("\ntime for mask function export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
  }

}

delete [] mat_temp;
delete [] vec_temp;
*/

