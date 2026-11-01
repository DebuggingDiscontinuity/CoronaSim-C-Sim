#include "pupil.h"

void pupil::Initialize(params * ps)
{
  param = ps;

  pupil_file      = param->pupil_file;
  pupil_spectral  = param->pupil_spectral;
  basis_order     = param->basis_order;
  K0              = param->K0;
  K1              = param->K1;
  dim_tran        = param->dim_tran;
  //pupil_region    = param->pupil_region;
  //lyot_region     = param->lyot_region;
  eigen_solver    = param->eigen_solver;
  perturbed_panel = param->perturbed_panel;

  // Setup Output Folder
  pupilDirName = "VTK_All_Planes";
  struct stat myStat;
  if(stat(pupilDirName.c_str(), &myStat) != 0)
  {
    if (((myStat.st_mode) & S_IFMT) == S_IFDIR)
    {} //pupilDirName is present
    else
    {
      mkdir(pupilDirName.c_str(), S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH);
    }
  }

  // Note: domain_id starts from 1
  main_pre(pupil_file, nodes_pupil, faces_pupil, domainId_pupil, dim_tran);

}


void pupil::Number_DoFs(long num_eig_calc)
{
  printf("\ninitializing pupil dofs ...\n");fflush(stdout);

  // massive initialization of dofs
  dof_nodes_pupil.resize(nodes_pupil.size());

  for (long i=0; i<nodes_pupil.size(); ++i) {
    dof_nodes_pupil[i].dof         = false;
    dof_nodes_pupil[i].dofIdx      = -1;
    dof_nodes_pupil[i].lyotDofIdx  = -1;
    dof_nodes_pupil[i].vertices[0] = -1;
    dof_nodes_pupil[i].vertices[1] = -1;
  }

  // assign dofs
  /*
  dof_tot_pupil = 0;

  for (long i = 0; i < faces_pupil.size(); ++ i) {
    if (faces_pupil[i].pupil) {
      for (long j = 0; j < 3; ++ j) {
        long gl_node = faces_pupil[i].vertices[j];
        if (!dof_nodes_pupil[gl_node].dof) {
          dof_nodes_pupil[gl_node].dof    = true;
          dof_nodes_pupil[gl_node].dofIdx = dof_tot_pupil++;
        }

        gl_node = faces_pupil[i].edge_midnodes[j];
        dof_nodes_pupil[gl_node].vertices[0] = faces_pupil[i].vertices[t_e2v[j][0]];
        dof_nodes_pupil[gl_node].vertices[1] = faces_pupil[i].vertices[t_e2v[j][1]];
      }
    }
  }
  */

  dof_tot_pupil = 0;

  // This is used to label panels
  for (long i = 0; i < domainId_pupil.size()-1; ++ i) {
    long j = domainId_pupil[i];
    domainId_pupil[i] = dof_tot_pupil;
    for ( ; j < domainId_pupil[i+1]; ++ j) {
      if (faces_pupil[j].pupil) {
        for (long k = 0; k < 3; ++ k) {
          long gl_node = faces_pupil[j].vertices[k];
          if (!dof_nodes_pupil[gl_node].dof) {
            dof_nodes_pupil[gl_node].dof    = true;
            dof_nodes_pupil[gl_node].dofIdx = dof_tot_pupil++;
          }

          gl_node = faces_pupil[j].edge_midnodes[k];
          dof_nodes_pupil[gl_node].vertices[0] = faces_pupil[j].vertices[t_e2v[k][0]];
          dof_nodes_pupil[gl_node].vertices[1] = faces_pupil[j].vertices[t_e2v[k][1]];
        }
      }
    }
  }
  domainId_pupil[domainId_pupil.size()-1] = dof_tot_pupil;

  dof_tot_lyot = 0;
  for (long i=0; i<nodes_pupil.size(); ++i) {
    if (nodes_pupil[i].lyot) dof_nodes_pupil[i].lyotDofIdx = dof_tot_lyot++;
    
  }
  long dummyIdx = dof_tot_lyot;
  if (dof_tot_lyot < nodes_pupil.size()) {
    for (long i=0; i<nodes_pupil.size(); ++i) {
      if (!nodes_pupil[i].lyot) dof_nodes_pupil[i].lyotDofIdx = dummyIdx++;
    }
  }
  if (dummyIdx != nodes_pupil.size()) {
    printf("\n\nLyot plane dof label error.\n\n");fflush(stdout);
    exit(1);
  }

  long num_elems = faces_pupil.size();

  num_pupil = 0;
  for (long rowIdx = 0; rowIdx < num_elems; ++ rowIdx) if (faces_pupil[rowIdx].pupil) ++num_pupil;

  pupil_faces.resize(num_pupil); num_pupil = 0;
  for (long rowIdx = 0; rowIdx < num_elems; ++ rowIdx) if (faces_pupil[rowIdx].pupil) pupil_faces[num_pupil++] = rowIdx;

  matSize_pupil = dof_tot_pupil*dof_tot_pupil;
  mat_A  = new double[matSize_pupil];
  mat_B  = new double[matSize_pupil];

  //num_eig = long(N_2D)+1 + param.extra_eigenvalues;
  num_eig = num_eig_calc;
  //num_eig = dof_tot_pupil;
  if (num_eig > dof_tot_pupil) num_eig = dof_tot_pupil;

  mat_Bi = new double*[domainId_pupil.size()-1];
  for (long i = 0; i < domainId_pupil.size()-1; ++ i) {
    long ni = domainId_pupil[i+1]-domainId_pupil[i];
    mat_Bi[i] = new double[ni*ni];
  }

  lambda = new double[num_eig];

  eig_X = new double*[domainId_pupil.size()-1];
  for (long i = 0; i < domainId_pupil.size()-1; ++ i) {
    long ni = domainId_pupil[i+1]-domainId_pupil[i];
    eig_X[i] = new double[ni*num_eig];
  }

  printf("\ntotal number of pupil elements   = %d\n",num_pupil);fflush(stdout);
  printf("total number of deg of freedom   = %d\n",dof_tot_pupil);fflush(stdout);
  printf("\ntotal number of lyot plane nodes = %d\n",dof_tot_lyot);fflush(stdout);
  printf("\n\nTotal number of eigenvalues to be calculated: %i\n\n", num_eig);fflush(stdout);
}


void pupil::Matrix_Assembly()
{
  printf("\nstart pupil matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  for (long ii = 0; ii < matSize_pupil; ++ ii) {mat_A[ii] = 0.0; mat_B[ii] = 0.0;}

  Spatial_Area  = 0.0;
  Spectral_Area = M_PI * K0*K0;

  std::vector<double> SA; SA.assign(maxNumThreads,0.0);

  long progressCnt = 0, progress = 0;

  // Matrix
  #pragma omp parallel for default(none) shared(std::cout,stdout,progressCnt,progress,SA) schedule(guided) num_threads(maxNumThreads)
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

    nym::Array<double,2>  jj_mat(dim_node,dim_node);
    nym::Vector<double,3> splxFld,  splxSrc;  // simplex coordinate
    double                wtFld,    wtSrc;    // weights
    nym::Vector<double,3> rFld,     rSrc;     // position vector
    std::vector<double>   jFfun,    jSfun;    // testing and basis functions
    double                jacFld,   jacSrc;   // Jacobian
    double                kernel;             // kernel of integration
    std::vector<long>     rowdofs(dim_node), coldofs(dim_node);

    for (long j=0; j<dim_node; ++j) rowdofs[j] = dof_nodes_pupil[faces_pupil[rowIdx].vertices[j]].dofIdx;

    for (long pupilColIdx = 0; pupilColIdx < num_pupil; ++ pupilColIdx) {

      long colIdx = pupil_faces[pupilColIdx];

      for (long j=0; j<dim_node; ++j) coldofs[j] = dof_nodes_pupil[faces_pupil[colIdx].vertices[j]].dofIdx;

      jj_mat = 0.0;

      if (rowIdx == colIdx) { // Singularity

        for (long ii=0; ii<npqa; ++ii) {

          splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
          tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil.data(),jacFld);
          wtFld = pqa.data(ii,3)*0.5*jacFld;
          node_func_point(splxFld, dim_node, jFfun);

          for (long jj=0; jj<npqa; ++jj) {

            splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
            tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil.data(),jacSrc);
            wtSrc = pqa.data(jj,3)*0.5*jacSrc;
            node_func_point(splxSrc, dim_node, jSfun);

            if (ii==jj) kernel = K0*K0/(4.0*M_PI);
            else        kernel = kernel_func(1,rFld,rSrc,K0);

            for (long mm=0; mm<dim_node; ++mm) {
              for (long nn=0; nn<dim_node; ++nn) {
                jj_mat(mm,nn) += jFfun[mm]*jSfun[nn]*kernel*wtFld*wtSrc;
              }
            }
          }
        }
      }

      else { // Non-singular

        for (long ii=0; ii<npqa; ++ii) {

          splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
          tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil.data(),jacFld);
          wtFld = pqa.data(ii,3)*0.5*jacFld;
          node_func_point(splxFld, dim_node, jFfun);

          for (long jj=0; jj<npqa; ++jj) {

            splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
            tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil.data(),jacSrc);
            wtSrc = pqa.data(jj,3)*0.5*jacSrc;
            node_func_point(splxSrc, dim_node, jSfun);

            kernel = kernel_func(1,rFld,rSrc,K0);

            for (long mm=0; mm<dim_node; ++mm) {
              for (long nn=0; nn<dim_node; ++nn) {
                jj_mat(mm,nn) += jFfun[mm]*jSfun[nn]*kernel*wtFld*wtSrc;
              }
            }
          }
        }
      }

      push_data_(dof_tot_pupil,dim_node,dim_node,rowdofs.data(),coldofs.data(),jj_mat.data(),mat_A);

    }


    // RHS

    jj_mat = 0.0;

    for (long ii=0; ii<npqa; ++ii) {

      splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
      tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil.data(),jacFld);
      wtFld = pqa.data(ii,3)*0.5*jacFld;
      node_func_point(splxFld, dim_node, jFfun);

      for (long mm=0; mm<dim_node; ++mm)
        for (long nn=0; nn<dim_node; ++nn)
          jj_mat(mm,nn) += jFfun[mm]*jFfun[nn]*wtFld;

      SA[threadID] += wtFld;

    }

    push_data_(dof_tot_pupil,dim_node,dim_node,rowdofs.data(),rowdofs.data(),jj_mat.data(),mat_B);

  }

  for (long ii = 0; ii < domainId_pupil.size()-1; ++ ii) {
    long ni = domainId_pupil[ii+1]-domainId_pupil[ii];
    for (long jj = 0; jj < ni; ++ jj) {
      long rIdx = domainId_pupil[ii] + jj;
      for (long kk = 0; kk < ni; ++ kk) {
        long cIdx = domainId_pupil[ii] + kk;
        // row major: row_val*colNum+col_val
        if (jj > kk)
          mat_Bi[ii][jj*ni+kk] = mat_B[cIdx*dof_tot_pupil+rIdx];
        else
          mat_Bi[ii][jj*ni+kk] = mat_B[rIdx*dof_tot_pupil+cIdx];
      }
    }
  }

  Spatial_Area = std::accumulate(SA.begin(), SA.end(), 0.0);
  N_2D = Spatial_Area * Spectral_Area / (4.0*M_PI*M_PI);
  printf("\n\nSpatial_Area  = %e", Spatial_Area);fflush(stdout);
  printf("\nSpectral_Area = %e", Spectral_Area);fflush(stdout);
  printf("\n   N_2D       = %e\n", N_2D);fflush(stdout);
  printf("\ntime for assembly: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}


void pupil::Update_Mask(long n_mask, long dof_mask, double mask_len, double *mask_func, long leading_dim_mask)
{
  num_mask     = n_mask;
  dof_tot_mask = dof_mask;
  mask_seg_len = mask_len;
  sln_mask_1Dk = mask_func;
  ld_mask      = leading_dim_mask;
}

void pupil::Update_Assembly(long mask_idx)
{
  printf("\nstart updated pupil matrix assembly...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  for (long ii = 0; ii < matSize_pupil; ++ ii) {mat_A[ii] = 0.0; mat_B[ii] = 0.0;}

  long progressCnt = 0, progress = 0;

  // Matrix
  #pragma omp parallel for default(none) shared(std::cout,stdout,progressCnt,progress, mask_idx) schedule(guided) num_threads(maxNumThreads)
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

    nym::Array<double,2>  jj_mat(dim_node,dim_node);

    nym::Vector<double,3> splxFld, splxSrc;       // simplex coordinate
    nym::Vector<double,2> splxMsk;
    double                wtFld, wtSrc, wtMsk;    // weights
    nym::Vector<double,3> rFld,  rSrc;            // position vector
    double                rMsk;
    std::vector<double>   jFfun, jSfun, jMfun;    // testing and basis functions
    double                jacFld, jacSrc, jacMsk; // Jacobian
    std::vector<long>     rowdofs(dim_node), coldofs(dim_node), mskdofs(dim_node_1D);

    double                kernel;                 // kernel of integration

    long rowIdx = pupil_faces[pupilRowIdx];
    for (long j=0; j<dim_node; ++j) rowdofs[j] = dof_nodes_pupil[faces_pupil[rowIdx].vertices[j]].dofIdx;

    for (long pupilColIdx = 0; pupilColIdx < num_pupil; ++ pupilColIdx) {

      long colIdx = pupil_faces[pupilColIdx];
      for (long j=0; j<dim_node; ++j) coldofs[j] = dof_nodes_pupil[faces_pupil[colIdx].vertices[j]].dofIdx;

      jj_mat = 0.0;

      for (long ii=0; ii<npqa; ++ii) {

        splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
        tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil.data(),jacFld);
        wtFld = pqa.data(ii,3)*0.5*jacFld;
        node_func_point(splxFld, dim_node, jFfun);

        for (long jj=0; jj<npqa; ++jj) {

          splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
          tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil.data(),jacSrc);
          wtSrc = pqa.data(jj,3)*0.5*jacSrc;
          node_func_point(splxSrc, dim_node, jSfun);

          // =============================================================
          // Calculate the Fourior transform of Mask
          double kernel = 0.0;
          for (long pIdx = 0; pIdx < num_mask; ++ pIdx) {

            for (long j=0; j<dim_node_1D; ++j) mskdofs[j] = pIdx + j;

            for (long kk=0; kk<npla; ++kk) {

              splxMsk = pla.data(kk,0), 1.0-pla.data(kk,0);
              lin_trans_1D(splxMsk.data(),rMsk,mask_seg_len,pIdx,jacMsk);
              wtMsk = pla.data(kk,1)*jacMsk;
              jMfun.resize(dim_node_1D);
              for (long i=0; i<dim_node_1D; ++i) jMfun[i] = splxMsk[i];

              double MskFunc = kernel_func(0,rFld,rSrc,rMsk);

              for (long nn=0; nn<dim_node_1D; ++nn)
              {
                kernel += jMfun[nn]*sln_mask_1Dk[(mask_idx-1)*dof_tot_mask+mskdofs[nn]]*MskFunc*wtMsk;
              }
            }
          }
          // =============================================================

          for (long mm=0; mm<dim_node; ++mm)
            for (long nn=0; nn<dim_node; ++nn)
              jj_mat(mm,nn) += jFfun[mm]*jSfun[nn]*kernel*wtFld*wtSrc;
        }
      }

      push_data_(dof_tot_pupil,dim_node,dim_node,rowdofs.data(),coldofs.data(),jj_mat.data(),mat_A);

    }

    jj_mat = 0.0;

    for (long ii=0; ii<npqa; ++ii) {

      splxFld = pqa.data(ii,0), pqa.data(ii,1), pqa.data(ii,2);
      tri_trans(splxFld.data(),rFld,faces_pupil[rowIdx],nodes_pupil.data(),jacFld);
      wtFld = pqa.data(ii,3)*0.5*jacFld;
      node_func_point(splxFld, dim_node, jFfun);

      for (long mm=0; mm<dim_node; ++mm)
        for (long nn=0; nn<dim_node; ++nn)
          jj_mat(mm,nn) += jFfun[mm]*jFfun[nn]*wtFld;
    }

    push_data_(dof_tot_pupil,dim_node,dim_node,rowdofs.data(),rowdofs.data(),jj_mat.data(),mat_B);

  }

  printf("\ntime for assembly: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}



void pupil::Pupil_Solve()
{
  printf("\nstart eigen solution...\n");fflush(stdout);

  double t1 = omp_get_wtime();

  double *mat_A0, *mat_B0;
  if (param->task_opt == 3) {
    mat_A0 = new double[matSize_pupil];
    mat_B0 = new double[matSize_pupil];
    for (int i = 0; i < dof_tot_pupil; ++i) {
      for (int j = 0; j < i; ++j)              // lower triangular matrix
        mat_A0[i*dof_tot_pupil+j] = mat_A[j*dof_tot_pupil+i];
      for (int j = i; j < dof_tot_pupil; ++j)  // upper triangular matrix + diagonal
        mat_A0[i*dof_tot_pupil+j] = mat_A[i*dof_tot_pupil+j];
    }
    for (int i = 0; i < dof_tot_pupil; ++i) {
      for (int j = 0; j < i; ++j)              // lower triangular matrix
        mat_B0[i*dof_tot_pupil+j] = mat_B[j*dof_tot_pupil+i];
      for (int j = i; j < dof_tot_pupil; ++j)  // upper triangular matrix + diagonal
        mat_B0[i*dof_tot_pupil+j] = mat_B[i*dof_tot_pupil+j];
    }
  }


  if (eigen_solver == 0) { // MKL

    eig_Val.assign(dof_tot_pupil,0.0);

#ifdef __SYMM_UP_TRI__
    // The first num_eig columns of eig_Vec contain the orthonormal eigenvectors of the matrix A corresponding
    // to the selected eigenvalues, with the i-th column of eig_Vec holding the eigenvector associated with eig_Val[i].
    long matSize = num_eig*dof_tot_pupil;
    eig_Vec.resize(matSize);
    s.dgeigen_symm(dof_tot_pupil, (double *)mat_A, (double *)mat_B, (double *)eig_Val.data(), (double *)eig_Vec.data(), num_eig);
    //s.dgeigen_nonsymm(dof_tot_pupil, (double *)mat_A, (double *)mat_B, (double *)eig_Val.data(), (double *)eig_Vec.data());

#else
    // The k-th component of the j-th right eigenvector vj is stored in
    // eig_Vec[(k - 1)*dof_tot_pupil + (j - 1)] for row major layout.
    double matSize = dof_tot_pupil*dof_tot_pupil;
    eig_Vec.resize(matSize);
    s.dgeigen_nonsymm(dof_tot_pupil, (double *)mat_A, (double *)mat_B, (double *)eig_Val.data(), (double *)eig_Vec.data());

#endif

  }

  /*
  else if (eigen_solver == 1) { // IFEAST

    int N    = dof_tot_pupil;
    FEAST_M0 = 2*num_eig;

    FEAST_work1 = new double [N*FEAST_M0];
    FEAST_work2 = new MKL_Complex16 [N*FEAST_M0];
    FEAST_Aq    = new double [FEAST_M0*FEAST_M0];
    FEAST_Bq    = new double [FEAST_M0*FEAST_M0];
    FEAST_res   = new double [FEAST_M0];

    eig_Val.assign(FEAST_M0,0.0);
    eig_Vec.resize(N*FEAST_M0);
    std::vector<double> X, Y;

    double alpha = 1.0;
    double beta  = 0.0;
    int    M;

    FEAST_Emin = 0.1;
    FEAST_Emax = 1.0;

    feastinit(FEAST_fpm);

    FEAST_fpm[ 0] = 1;    // Print runtime comments
    FEAST_fpm[ 9] = 0;    // Don't store linear system factorizations
    FEAST_fpm[39] = 1;    // Search interval option for sparse Hermitian drivers:
                          //  0: search interval provided by user [default]
                          // -1: search M0/2 lowest  eigenvalues - return search interval
                          //  1: search M0/2 largest eigenvalues - return search interval
    FEAST_fpm[42] = 1;    // Automatic switch from FEAST to IFEAST drivers (0:feast, 1:ifeast)
    FEAST_fpm[44] = 1;    // Accuracy of BiCGStab in IFEAST �� = 10^{?fpm(45-1)} [default: 1]
    FEAST_fpm[45] = 40;   // Maximum #iterations for BiCGStab in IFEAST [default: 40]

    int ijob = -1; // initialization

    while ( ijob != 0 ) {

      dfeast_srci ( &ijob, &N, &FEAST_Ze, FEAST_work1, FEAST_work2, FEAST_Aq, FEAST_Bq,
                    FEAST_fpm, &FEAST_epsout, &FEAST_loop, &FEAST_Emin, &FEAST_Emax,
                    &FEAST_M0, eig_Val.data(), eig_Vec.data(), &FEAST_M, FEAST_res,
                    &FEAST_info );

      switch ( ijob ) {
        case 10 : // Factorize the complex matrix Az <=(ZeB?A) ? or factorize a preconditioner of ZeB?A
                  // REMARK: Az can be formed and factorized using single precision arithmetic
          printf(" Factorize the complex matrix or its preconditioner. -- Not Needed. \n");
          break;

        case 11 : // Solve the linear system with fpm( 23 ) rhs; Az ? Qz = work2( 1:N, 1:fpm(23) )
                  // Result (in place) in work2 <= Qz( 1:N, 1:fpm(23) )
                  // REMARKS: ?Solve can be performed in single precision
                  //          ?Low accuracy iterative solver are ok
          printf(" Solve the linear system. -- Not Needed. \n");
          break;

        case 30 : // Perform multiplication A ? X ( 1:N, i:j ) result in work1( 1:N, i:j )
                  // where i=fpm( 24 ) and j=fpm(24)+fpm(25)?1

          M = FEAST_fpm[24];
          X.resize(N*M);
          Y.resize(N*M);
          for (int ii = 0; ii < N; ++ii) {
            for (int jj = 0; jj < M; ++jj) {
              int col = FEAST_fpm[23] + jj;
              X[jj*N+ii] = eig_Vec[col*N+ii];
            }
          }

          cblas_dsymm ( CblasRowMajor, CblasLeft, CblasUpper, N, M, alpha, (double*)mat_A, N, (double*)X.data(), M,
                        beta, (double*)Y.data(), M );

          for (int ii = 0; ii < N; ++ii) {
            for (int jj = 0; jj < M; ++jj) {
              int col = FEAST_fpm[23] + jj;
              FEAST_work1[col*N+ii] = Y[jj*N+ii];
            }
          }

          break;

        case 40 : // Perform multiplication B ? X ( 1:N, i:j ) result in work1( 1:N, i:j )
                  // where i=fpm( 24 ) and j=fpm(24)+fpm(25)?1
                  // REMARK: user must set work1( 1:N, i:j ) = X( 1:N, i:j ) if B=I

          M = FEAST_fpm[24];
          X.resize(N*M);
          Y.resize(N*M);
          for (int ii = 0; ii < N; ++ii) {
            for (int jj = 0; jj < M; ++jj) {
              int col = FEAST_fpm[23] + jj;
              X[jj*N+ii] = eig_Vec[col*N+ii];
            }
          }

          cblas_dsymm ( CblasRowMajor, CblasLeft, CblasUpper, N, M, alpha, (double*)mat_B, N, (double*)X.data(), M,
                        beta, (double*)Y.data(), M );

          for (int ii = 0; ii < N; ++ii) {
            for (int jj = 0; jj < M; ++jj) {
              int col = FEAST_fpm[23] + jj;
              FEAST_work1[col*N+ii] = Y[jj*N+ii];
            }
          }

          break;

        default :
          printf(" Some other operation is encountered. -- Shouldn't happen. \n");
          break;
      }
    }

    /-*!!!!!!!!!! REPORT !!!!!!!!!*-/
    if (FEAST_info!=0) {
      printf(" dfeast_srci -- failed \n");
      printf("FEAST OUTPUT INFO %d\n",FEAST_info);
    }
    if (FEAST_info==0) {
      printf(" dfeast_srci -- success \n");
      printf("*************************************************\n");
      printf("************** REPORT ***************************\n");
      printf("*************************************************\n");
      printf("Search interval: [Emin, Emax] = [%.15e, %.15e]\n", FEAST_Emin, FEAST_Emax);
      printf("The total number of BicGstab iterations: %d\n", FEAST_fpm[59]);
      printf("Eigenvalues/Residuals\n");
      for (int i=0;i<FEAST_M;++i) printf("   %d %.15e %.15e\n",i+1,eig_Val[i],*(FEAST_res+i));
    }

  }
  */

  for (long ii = num_eig-1; ii >= 0; -- ii) {
    lambda[num_eig-ii-1] = eig_Val[ii];
  }
  for (long dIdx = 0; dIdx < domainId_pupil.size()-1; ++ dIdx) {
    long ni = domainId_pupil[dIdx+1]-domainId_pupil[dIdx];
    for (long ii = 0; ii < ni; ++ ii) {
      for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {
        long idx = (ii+domainId_pupil[dIdx])*num_eig+eigIdx;
        eig_X[dIdx][ii*num_eig+(num_eig-eigIdx-1)] = eig_Vec[idx];
      }
    }
  }

  // Normalization
  // This normalization is only for plotting purposes.
  // eig_X is the ortho-normalized vector: eig_X^T * B *eig_X = I
  // eig_X is defined on every pupil panel
  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    float max = -1E6, min = 1E6;
    for (long ii = 0; ii < dof_tot_pupil; ++ ii) {
      long idx = ii*num_eig+eigIdx;
      if (max < eig_Vec[idx]) max = eig_Vec[idx];
      if (min > eig_Vec[idx]) min = eig_Vec[idx];
    }
    if (fabs(max)<fabs(min)) max = min;

    #pragma omp parallel for default(none) shared(max,eigIdx) schedule(guided) num_threads(maxNumThreads)
    for (long ii = 0; ii < dof_tot_pupil; ++ ii) {
      long idx = ii*num_eig+eigIdx;
      eig_Vec[idx] /= max;
    }

  }

  printf("\n==========================================================\n");fflush(stdout);
  for (long ii = num_eig-1; ii >= 0; -- ii) {
    printf("\nlambda[%3i] = %.8e\t1-lambda[%3i] = %.8e", num_eig-ii,eig_Val[ii], num_eig-ii,1.0-eig_Val[ii]); // output index starts from 1
    fflush(stdout);
  }
  printf("\n\n==========================================================\n");fflush(stdout);

  if (param->task_opt == 3) {
    printf("\nResidual calculated using a flat-top FPM and optimized pupil: \n");fflush(stdout);
    s.d_residual2(dof_tot_pupil, dof_tot_pupil, mat_A0, mat_B0, eig_Vec.data());
    printf("\n\n==========================================================\n");fflush(stdout);
    delete [] mat_A0;
    delete [] mat_B0;
  }

  printf("\ntime for eigen solution: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void pupil::Sensitivity()
{
  double t1 = omp_get_wtime();

  long M = domainId_pupil.size()-1;
  long L = num_eig;

  // All matrices are row-majored
  double **XHB = new double* [M];
  for (long ii = 0; ii < M; ++ ii) {
    long ni = domainId_pupil[ii+1]-domainId_pupil[ii];
    XHB[ii] = new double [L*ni];
  }
  double **XHBX = new double* [M];
  for (long ii = 0; ii < M; ++ ii) {
    XHBX[ii] = new double [L*L];
  }
  #pragma omp parallel for default(none) shared(M,L,XHB,XHBX) schedule(guided) num_threads(maxNumThreads)
  for (long jj = 0; jj < M; ++ jj) {
    long ni = domainId_pupil[jj+1]-domainId_pupil[jj];
    MMP(ni,L, eig_X[jj], false, ni,ni, mat_Bi[jj], true, XHB[jj] );
    MMP(L,ni, XHB[jj]  , true , ni,L,  eig_X[jj] , true, XHBX[jj]);
  }

  Write_Local_Orthogonal_Vec(XHBX,0); // 0: write the 1st column
  printf("\nlocal orthogonal vector exported.\n");fflush(stdout);
  return;

  // Perturbation Matrices
  std::complex<double> **perturb_Mat; perturb_Mat = new std::complex<double>* [perturbed_panel.size()];
  for (long iIdx = 0; iIdx < perturbed_panel.size(); ++ iIdx) perturb_Mat[iIdx] = new std::complex<double> [L*L];

  long z_Tot = 20;
  for (long z_Idx = 0; z_Idx < z_Tot; ++ z_Idx) {

    std::complex<double> perturb   = std::exp(-ZJ*2.0*M_PI*double(z_Idx)/double(z_Tot)); // exp(-ikz)
    std::complex<double> perturb_s = std::exp( ZJ*2.0*M_PI*double(z_Idx)/double(z_Tot)); // exp(+ikz)

    for (long iIdx = 0; iIdx < perturbed_panel.size(); ++ iIdx) {

      long ii = perturbed_panel[iIdx];
      long ni = domainId_pupil[ii+1]-domainId_pupil[ii];
      std::complex<double> *XHBPS  = new std::complex<double> [L*ni];
      std::complex<double> *XHBP   = new std::complex<double> [L*ni];
      std::complex<double> *XHBPSX = new std::complex<double> [L*L];
      std::complex<double> *XHBPX  = new std::complex<double> [L*L];
      std::complex<double> *ADDS   = new std::complex<double> [L*L]; for (long idx=0;idx<L*L;++idx) ADDS[idx]=ZZERO;
      std::complex<double> *ADD    = new std::complex<double> [L*L]; for (long idx=0;idx<L*L;++idx) ADD [idx]=ZZERO;

      // jj == ii
      for (long m = 0; m < L*ni; ++ m) {
        XHBPS[m] = XHB[ii][m]*perturb_s;
        XHBP [m] = XHB[ii][m]*perturb  ;
      }
      MMP(L,ni, XHBPS, true, ni,L, eig_X[ii], true, XHBPSX);
      MMP(L,ni, XHBP , true, ni,L, eig_X[ii], true, XHBPX );

      for (long jj = 0; jj < ii; ++ jj) {
        for (long idx=0;idx<L*L;++idx) {
          ADDS[idx] += XHBX[jj][idx];
          ADD [idx] += XHBX[jj][idx];
        }
      }
      for (long idx=0;idx<L*L;++idx) {
        ADDS[idx] += XHBPSX[idx];
        ADD [idx] += XHBPX [idx];
      }
      for (long jj = ii+1; jj < M; ++ jj) {
        for (long idx=0;idx<L*L;++idx) {
          ADDS[idx] += XHBX[jj][idx];
          ADD [idx] += XHBX[jj][idx];
        }
      }

      for (long idx=0;idx<L;++idx) {
        for (long jdx=0;jdx<L;++jdx) {
          ADDS[idx*L+jdx] *= lambda[jdx];
        }
      }

      MMP(L,L, ADDS, true, L,L, ADD, true, perturb_Mat[iIdx]);

    }

    Write_Perturb_Mat(z_Idx, z_Tot, perturb_Mat);
  }


  // Sensitivity Matrix
  double **sensity_Mat; sensity_Mat = new double* [perturbed_panel.size()];
  for (long iIdx = 0; iIdx < perturbed_panel.size(); ++ iIdx) sensity_Mat[iIdx] = new double [L*L];
  for (long iIdx = 0; iIdx < perturbed_panel.size(); ++ iIdx) {
    long ii = perturbed_panel[iIdx];
    for (long mm = 0; mm < L; ++ mm) {
      for (long nn = 0; nn < L; ++ nn) {
        sensity_Mat[iIdx][mm*L+nn] = 2.0*M_PI*XHBX[ii][mm*L+nn]*(lambda[nn]-lambda[mm]);
      }
    }
  }

  Write_Sensity_Mat(sensity_Mat);

  printf("\nperturbed and sensitivity matrices exported.\n");fflush(stdout);

  printf("\ntime for perturbed and sensitivity matrices export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}


void pupil::Write_Perturb_Mat(long zIdx, long zTot, std::complex<double> ** pMat)
{
  std::stringstream z_i, z_t;
  z_i << zIdx; z_t << zTot;
  std::string zi_str(z_i.str());
  std::string zt_str(z_t.str());
  std::string fileName = pupilDirName + "/Perturb_Mat_" + zi_str + "_" + zt_str + ".m";

  ofstream outputFile(fileName.c_str());
  outputFile.precision(8);
  outputFile << std::scientific;

  for (long iIdx = 0; iIdx < perturbed_panel.size(); ++ iIdx) {

    long ii = perturbed_panel[iIdx]+1;
    outputFile << "Perturb_Mat_" << ii << " = [" << std::endl;
    for (long mm = 0; mm < num_eig; ++ mm) {
      for (long nn = 0; nn < num_eig; ++ nn) {
        double re = std::real(pMat[iIdx][mm*num_eig+nn]);
        double im = std::imag(pMat[iIdx][mm*num_eig+nn]);
        if (im >= 0.0)
          outputFile << "\t" << re << " + 1i*" <<  im << "\t";
        else
          outputFile << "\t" << re << " - 1i*" << -im << "\t";
      }
      outputFile << std::endl;
    }
    outputFile << "];" << std::endl << std::endl << std::endl;
  }

  outputFile.close();
}

void pupil::Write_Sensity_Mat(double ** pMat)
{
  std::string fileName = pupilDirName + "/Sensitivity_Mat.m";

  ofstream outputFile(fileName.c_str());
  outputFile.precision(8);
  outputFile << std::scientific;

  for (long iIdx = 0; iIdx < perturbed_panel.size(); ++ iIdx) {

    long ii = perturbed_panel[iIdx]+1;
    outputFile << "Sensitivity_Mat_" << ii << " = [" << std::endl;
    for (long mm = 0; mm < num_eig; ++ mm) {
      for (long nn = 0; nn < num_eig; ++ nn) {
        double im = pMat[iIdx][mm*num_eig+nn];
        if (im >= 0.0)
          outputFile << "\t" << " 1i*" <<  im << "\t";
        else
          outputFile << "\t" << "-1i*" << -im << "\t";
      }
      outputFile << std::endl;
    }
    outputFile << "];" << std::endl << std::endl << std::endl;
  }

  outputFile.close();
}

void pupil::Write_Local_Orthogonal_Vec(double ** DMat, int Idx)
{
  long M = domainId_pupil.size()-1;
  long L = num_eig;

  std::stringstream ss; ss << Idx;

  // == col ==
  std::string fileName1 = pupilDirName + "/Local_Orthogonal_Col" + ss.str() + ".m";

  ofstream outputFile1(fileName1.c_str());
  outputFile1.precision(8);
  outputFile1 << std::scientific;

  long cIdx = Idx;
  for (long ii = 0; ii < M; ++ ii) {

    outputFile1 << "Local_Orthogonal_Col(:," << ii+1 << ") = [" << std::endl;
    double D = DMat[ii][cIdx];
    outputFile1 << "\t" << D;
    for (long rIdx = 1; rIdx < L; ++ rIdx) {
      double D = DMat[ii][rIdx*L+cIdx];
      outputFile1 << ";\t" << D;
    }
    outputFile1 << std::endl;
    outputFile1 << "];" << std::endl << std::endl << std::endl;
  }

  outputFile1.close();

  // == row ==
  // This is not needed since D_w is a symmetric matrix
  /*
  std::string fileName2 = pupilDirName + "/Local_Orthogonal_Row" + ss.str() + ".m";

  ofstream outputFile2(fileName2.c_str());
  outputFile2.precision(8);
  outputFile2 << std::scientific;

  long rIdx = Idx;
  for (long ii = 0; ii < M; ++ ii) {

    outputFile2 << "Local_Orthogonal_Row(" << ii+1 << ",:) = [" << std::endl;
    double D = DMat[ii][rIdx*L];
    outputFile2 << "\t" << D;
    for (long cIdx = 1; cIdx < L; ++ cIdx) {
      double D = DMat[ii][rIdx*L+cIdx];
      outputFile2 << ",\t" << D;
    }
    outputFile2 << std::endl;
    outputFile2 << "];" << std::endl << std::endl << std::endl;
  }

  outputFile2.close();
  */
}

void pupil::VTK_export(long iterCnt)
{
  printf("\nstart eigen export...\n");fflush(stdout);

  double t1 = omp_get_wtime();

  long triNum = faces_pupil.size();
  long nodNum = nodes_pupil.size();

  long expNum = 1; // Number of export quantities

  float ** fieldExp;
  fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) {
    fieldExp[ii] = new float [nodNum]; //scalar
    #pragma omp parallel for default(none) shared(ii, nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[ii][jj] = 0.0;
  }

  printf("\nexporting eigen result: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      //if (!nodes_pupil[inode].boundary && nodes_pupil[inode].res_out) {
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
              tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil.data(),jacSrc);
              wtSrc = pqa.data(jj,3)*0.5*jacSrc;
              node_func_point(splxSrc, dim_node, jSfun);

              kernel = kernel_func(1,rFld,rSrc,K0);

              for (long nn=0; nn<dim_node; ++nn) {
                //dof = local_to_global_dof_node(faces_pupil[colIdx],dof_nodes_pupil.data(),nn);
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

    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Pupil"); export_names[0] = export_name_strings[0].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    //std::stringstream i_ss;
    //i_ss << iterCnt;
    //std::string i_str(i_ss.str());

    std::string fileName = pupilDirName + "/Pupil_" + f_str; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_pupil.data(), nodes_pupil.size(),
                                  faces_pupil.data(), faces_pupil.size(), export_names.data(), fieldExp, expNum);
  }

  printf("\neigen-values and eigen-functions exported.\n");fflush(stdout);
  printf("\ntime for eigen export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}

void pupil::Scatter_Output()
{
  printf("\nstart pupil incident and scattered fields export...\n");fflush(stdout);

  double t1 = omp_get_wtime();

  long triNum = faces_pupil.size();
  long nodNum = nodes_pupil.size();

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
              tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil.data(),jacSrc);
              wtSrc = pqa.data(jj,3)*0.5*jacSrc;
              node_func_point(splxSrc, dim_node, jSfun);

              kernel = kernel_func(1,rFld,rSrc,K0);

              for (long nn=0; nn<dim_node; ++nn) {
                //dof = local_to_global_dof_node(faces_pupil[colIdx],dof_nodes_pupil.data(),nn);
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

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      if (nodes_pupil[inode].res_out) {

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
            tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil.data(),jacSrc);
            wtSrc = pqa.data(jj,3)*0.5*jacSrc;
            node_func_point(splxSrc, dim_node, jSfun);

            kernel = kernel_func(1,rFld,rSrc,K0);

            for (long nn=0; nn<dim_node; ++nn) {
              //dof = local_to_global_dof_node(faces_pupil[colIdx],dof_nodes_pupil.data(),nn);
              dof = dof_nodes_pupil[faces_pupil[colIdx].vertices[nn]].dofIdx;
              if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
              eigenfunc += jSfun[nn]*kernel*wtSrc*eig_Vec[dof*num_eig+eigIdx];
            }
          }
        }
        fieldExp[1][inode] = eigenfunc;
      }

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

    std::string fileName = pupilDirName + "/PupilDesign_Scattered_" + f_str; // + "_iter_" + i_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_pupil.data(), nodes_pupil.size(),
                                  faces_pupil.data(), faces_pupil.size(), export_names.data(), fieldExp, expNum);
  }

  printf("\n\neigen-values, incident, and scattered fields exported.\n");fflush(stdout);
  printf("\ntime for scatter export: %f.\n",omp_get_wtime()-t1);fflush(stdout);
}


void pupil::Calculate_Throughput(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val)
{
  // Check: are we considering a circular pupil and optimizing for the pupil?
  // if not, don't continue
  if (param->pupil_opt != 1 || param->task_opt != 1)
    return;

  double t1 = omp_get_wtime();

  // Here we first assume phi_i = 0, since we start by considering circular pupil, phi_i doesn't matter
  double phi_i = 0;

  double alpha_i;
  double alpha_max = 10;//60 * M_PI / 180; // max value of alpha_i. Here set as 60 degrees. This can be changed.
  int alpha_cnt = 50;//20;

  std::vector<double> Residual;
  Residual.resize(alpha_cnt + 1);

  printf("\nstart residual calculation with flat-top mask ..."); fflush(stdout);
  printf("\n  %d incident angles are considered \n\n", alpha_cnt); fflush(stdout);

  cout << " Eig vec size: " << eig_Vec.size() << "\n";

  long eigIdx = eIdxIpt;
  double D = 2.0 * param->pupil_radius;
  for (int inc = 0; inc <= alpha_cnt; ++inc) // Consider here (alpha_cnt + 1) different incident angles
  {
    long progressCnt = 0, progress = 0;

    // std::cin >> waitvar;
    alpha_i = inc * alpha_max / alpha_cnt;
 
    std::vector<double> Res, Den;
    Res.assign(maxNumThreads, 0.0);
    Den.assign(maxNumThreads, 0.0);
 

#pragma omp parallel for default(none) shared(std::cout, std::cin, stdout, maxNumThreads, triNum, nodNum, eigIdx, ZJ, D, alpha_i, phi_i, inc, alpha_max, alpha_cnt, Res,Den, progressCnt, progress) schedule(guided) num_threads(maxNumThreads)
    for (long iTri = 0; iTri < triNum; ++iTri)
    { // This is to loop through all triangles on Lyot plane

#pragma omp critical
      {
        long pgs = long(progressCnt * 100 / nodNum);
        if (pgs == progress)
        {
          printf("%i%% ", progress);
          fflush(stdout);
          ++progress;
        }
        ++progressCnt;
      }

      long threadID = omp_get_thread_num();

      face *tri = &(faces_pupil[iTri]);
      if (!tri->lyot)
        continue; // This is not a lyot triangle

      nym::Vector<double, 3> splxLyt, splxPil; // simplex coordinate
      //nym::Vector<double, 2> splxMsk;          // simplex coordinate
      double wtLyt, wtPil;              // weights, wtMsk
      nym::Vector<double, 3> rLyt, rPil;       // position vector
      //double rMsk;                             // source position (k)
      std::vector<double> jLfun, jPfun;        // testing and basis functions
      double jacLyt, jacPil;           // Jacobian, jacMsk
      std::vector<long> lyodofs(dim_node), pildofs(dim_node); //coldofs(dim_node_1D)

      // This is the coordinate of the center node on a Lyot triangle
      splxLyt = 1. / 3, 1. / 3, 1. / 3;
      tri_trans(splxLyt.data(), rLyt, *tri, nodes_pupil.data(), jacLyt);
      wtLyt = 1.0 * 0.5 * jacLyt; // center point, weight = 1.0
      node_func_point(splxLyt, dim_node, jLfun);

      std::complex<double> Psi_A_inc = std::exp(ZJ * 2.0 * M_PI / D * alpha_i * (rLyt[0] * std::cos(phi_i) + rLyt[1] * std::sin(phi_i)));

      std::complex<double> pilFunc = 0.0;
      for (long nn = 0; nn < dim_node; ++nn){
        lyodofs[nn] = dof_nodes_pupil[tri->vertices[nn]].dofIdx;
        pilFunc += jLfun[nn] * eig_Vec[lyodofs[nn] * num_eig + eigIdx];
      }

      std::complex<double> Psi_A = Psi_A_inc*pilFunc;


      std::complex<double> integral = 0.0;

      //  =============================================================
      //  Calculate the Hankel transform of pupil with incident exoplanet light
      //  Integrate in pupil plane with a general shape
      std::complex<double> kernel;
      for (long pIdx = 0; pIdx < num_pupil; ++pIdx){

        long cIdx = pupil_faces[pIdx];

        for (long j = 0; j < dim_node; ++j)
        {
          pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
          if (pildofs[j] < 0)
          {
            printf("\n\tpildofs[j] = %i", pildofs[j]); fflush(stdout);
          }
        }

        for (long kk = 0; kk < npqb; ++kk){

          splxPil = pqb.data(kk, 0), pqb.data(kk, 1), pqb.data(kk, 2);
          tri_trans(splxPil.data(), rPil, faces_pupil[cIdx], nodes_pupil.data(), jacPil);
          wtPil = pqb.data(kk, 3) * 0.5 * jacPil;
          node_func_point(splxPil, dim_node, jPfun);

          nym::Vector<double,3> r = rLyt - rPil;
          double rn = sqrt(r(0)*r(0)+r(1)*r(1)+r(2)*r(2));
          if (rn < 1e-6)
            kernel = K0 * K0 / (4.0 * M_PI);
          else
            kernel = kernel_func(1, rLyt, rPil, K0);

          std::complex<double> Psi_Ap = std::exp(ZJ * 2.0 * M_PI / D * alpha_i * (rPil[0] * std::cos(phi_i) + rPil[1] * std::sin(phi_i)));

          pilFunc = 0.0;
          for (long nn = 0; nn < dim_node; ++nn){
            pilFunc += jPfun[nn] * eig_Vec[pildofs[nn] * num_eig + eigIdx];
          }
          
          integral += Psi_Ap*pilFunc * kernel * wtPil;

        }
      }
      // =============================================================

      Res[threadID] += std::norm(Psi_A - integral) * wtLyt; // quadrature using only the center point of a triangle
      Den[threadID] += std::norm(Psi_A) * wtLyt;

    }

    double I = 0.0, D = 0.0;
    for (int i = 0; i < maxNumThreads; ++i) {
      I += Res[i];
      D += Den[i];
    }
    Residual[inc] = I/D;

  }


  printf("\n\ntime for calculating residual: %f.\n", omp_get_wtime() - t1);
  fflush(stdout);

  printf("\nstart residual export...\n");
  fflush(stdout);

  std::string fileName = pupilDirName + "/Residual.m";

  ofstream outputFile(fileName.c_str());

  outputFile << "alpha_i = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc)
    outputFile << inc * alpha_max / alpha_cnt << "\t";
  outputFile << "\n];" << std::endl;

  outputFile << "residual = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc)
    outputFile << Residual[inc] << "\t";
  outputFile << "];" << std::endl;

  double rM = Residual[0];
  for (int inc = 1; inc <= alpha_cnt; ++inc)
  {
    if (rM < Residual[inc]) rM = Residual[inc];
  }
  for (int inc = 0; inc <= alpha_cnt; ++inc)
    Residual[inc] /= rM;

  outputFile << "residual_normalized = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc)
    outputFile << Residual[inc] << "\t";
  outputFile << "];" << std::endl;

  outputFile << "residual_dB = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc)
    outputFile << 10.0 * std::log10(Residual[inc]) << "\t";
  outputFile << "];" << std::endl;

  outputFile.close();

  printf("\nresidual exported.\n");fflush(stdout);
}

void pupil::Calculate_Throughput_1DK(std::string pupilDirName, long eIdxIpt, long triNum, long nodNum, std::vector<double> &eig_Val, long num_mask_ipt)
{
  // Check: are we considering a circular pupil and optimizing for the pupil and mask?
  // if not, don't continue
  if (param->pupil_opt != 1 || param->task_opt != 3) return;

  double t1 = omp_get_wtime();

  num_mask = num_mask_ipt;

  // Here we first assume phi_i = 0, since we start by considering circular pupil, phi_i doesn't matter
  double phi_i = 0;

  double alpha_i;
  double alpha_max = 10;//60 * M_PI / 180; // max value of alpha_i. Here set as 60 degrees. This can be changed.
  int    alpha_cnt = 50;//20;

  std::vector<double> Residual; Residual.resize(alpha_cnt+1);

  printf("\nstart residual calculation with 1D_k mask ...");fflush(stdout);
  printf("\n  %d incident angles are considered \n\n", alpha_cnt);fflush(stdout);

  cout << " Eig vec size: " << eig_Vec.size() << "\n";

  long eigIdx = eIdxIpt;
  double D = 2.0 * param->pupil_radius;
  for (int inc = 0; inc <= alpha_cnt; ++inc) // Consider here (alpha_cnt + 1) different incident angles
  {
    double t2 = omp_get_wtime();

    alpha_i = inc * alpha_max / alpha_cnt;
    printf("\n  incident angle %d: %f\n    ",inc, alpha_i);fflush(stdout);

    std::vector<double> Res, Den;
    Res.assign(maxNumThreads, 0.0);
    Den.assign(maxNumThreads, 0.0);

    long progressCnt = 0, progress = 0;
    #pragma omp parallel for default(none) shared(std::cout,stdout, maxNumThreads, triNum, nodNum, eigIdx, ZJ, D, alpha_i, phi_i, inc, alpha_max, alpha_cnt, Res,Den, progressCnt, progress) schedule(guided) num_threads(maxNumThreads)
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
      std::vector<double>   jMfun,  jPfun,  jLfun;  // testing and basis functions
      double                jacLyt, jacMsk, jacPil; // Jacobian
      std::vector<long>     coldofs(dim_node_1D), pildofs(dim_node), lyodofs(dim_node);
      
      // This is the coordinate of the center node on a Lyot triangle
      splxLyt = 1./3, 1./3, 1./3;
      tri_trans(splxLyt.data(),rLyt,*tri,nodes_pupil.data(),jacLyt);
      wtLyt = 1.0*0.5*jacLyt; // center point, weight = 1.0
      node_func_point(splxLyt, dim_node, jLfun);

      std::complex<double> Psi_A_inc = std::exp(ZJ*2.0*M_PI/D * alpha_i * (rLyt[0]*std::cos(phi_i)+rLyt[1]*std::sin(phi_i)));

      std::complex<double> pilFunc = 0.0;
      for (long nn = 0; nn < dim_node; ++nn){
        lyodofs[nn] = dof_nodes_pupil[tri->vertices[nn]].dofIdx;
        pilFunc += jLfun[nn] * eig_Vec[lyodofs[nn] * num_eig + eigIdx];
      }

      std::complex<double> Psi_A = Psi_A_inc*pilFunc;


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
          for (long pIdx = 0; pIdx < num_pupil; ++ pIdx) {
          
            long cIdx = pupil_faces[pIdx];
          
            for (long j=0; j<dim_node; ++j) {
              pildofs[j] = dof_nodes_pupil[faces_pupil[cIdx].vertices[j]].dofIdx;
              if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
            }
          
            for (long kk=0; kk<npqb; ++kk) {
          
              splxPil = pqb.data(kk,0), pqb.data(kk,1), pqb.data(kk,2);
              tri_trans(splxPil.data(),rPil,faces_pupil[cIdx],nodes_pupil.data(),jacPil);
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
          // =============================================================
     
          for (long nn=0; nn<dim_node_1D; ++nn) {
            long coldof = coldofs[nn];
            if (coldof == -1) continue;
            integral += jMfun[nn]*sln_mask_1Dk[coldof] * kernel * wtMsk;
          }
        }
      }

      Res[threadID] += std::norm(Psi_A - integral) * wtLyt; // quadrature using only the center point of a triangle
      Den[threadID] += std::norm(Psi_A) * wtLyt;
    }

    double I = 0.0, D = 0.0;
    for (int i = 0; i < maxNumThreads; ++i) {
      I += Res[i];
      D += Den[i];
    }
    Residual[inc] = I/D;
    printf("\n    light residual = %e",I);fflush(stdout);
    printf("\n    time spent: %f.\n",omp_get_wtime()-t2);fflush(stdout);
  }
  printf("\n\ntotal time for calculating residual: %f.\n",omp_get_wtime()-t1);fflush(stdout);

  printf("\nstart residual export...\n");fflush(stdout);

  std::string fileName = pupilDirName + "/Residual.m";

  ofstream outputFile(fileName.c_str());

  outputFile << "alpha_i = [" << std::endl;
  for (int inc = 0; inc <= alpha_cnt; ++inc) outputFile << inc * alpha_max / alpha_cnt << "\t";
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

void pupil::Finalize()
{
  delete [] mat_A;
  delete [] mat_B;

  for (long i = 0; i < domainId_pupil.size()-1; ++ i) {
    delete [] mat_Bi[i];
    delete [] eig_X[i];
  }
  delete [] mat_Bi;
  delete [] eig_X;
  delete [] lambda;
}
