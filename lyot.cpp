#include "lyot.h"

void lyot::Initialize(params * ps)
{
  param = ps;

  lyot_size      = param->lyot_size;
  basis_order    = param->basis_order;

  // K0 is the radius of the mask.
  K0             = param->K0;
  K1             = param->K1;
  dim_tran       = param->dim_tran;

  // 0: No mask;
  // 1: flat-top mask;
  // 2: least-square optimized mask;
  // 3: Read mask result from file.
  mask_opt       = param->mask_opt;

  lyot_file   = param->lyot_file;
  //lyot_region.assign(1,1);
  lyot_region.resize(5); for (int ii=0;ii<5;++ii) lyot_region[ii]=ii+1;
  //main_pre(lyot_file, nodes_lyot, faces_lyot, domainId_lyot, dim_tran, lyot_region, lyot_region);


  // Setup Output Folder
  /*
  lyotDirName = "VTK_Lyot";
  struct stat myStat;
  if(stat(lyotDirName.c_str(), &myStat) != 0)
  {
    if (((myStat.st_mode) & S_IFMT) == S_IFDIR)
    {} //lyotDirName is present
    else
    {
      mkdir(lyotDirName.c_str(), S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH);
    }
  }
  */

}


void lyot::Number_DoFs()
{
    // added code, could be wrong


    // end of added code

  printf("\ninitializing lyot dofs ...\n");fflush(stdout);

  dof_nodes_lyot.resize(nodes_lyot.size());
  for (long i=0; i<nodes_lyot.size(); ++i) {
    dof_nodes_lyot[i].dof         = false;
    dof_nodes_lyot[i].dofIdx      = -1;
    dof_nodes_lyot[i].vertices[0] = -1;
    dof_nodes_lyot[i].vertices[1] = -1;
  }

  dof_tot_lyot = 0;

  // assign dofs
  for (long i = 0; i < faces_lyot.size(); ++ i) {
    if (faces_lyot[i].pupil) {
      for (long j = 0; j < 3; ++ j) {
        long gl_node = faces_lyot[i].vertices[j];
        if (!dof_nodes_lyot[gl_node].dof) {
          dof_nodes_lyot[gl_node].dof    = true;
          dof_nodes_lyot[gl_node].dofIdx = dof_tot_lyot++;
        }

        gl_node = faces_lyot[i].edge_midnodes[j];
        dof_nodes_lyot[gl_node].vertices[0] = faces_lyot[i].vertices[t_e2v[j][0]];
        dof_nodes_lyot[gl_node].vertices[1] = faces_lyot[i].vertices[t_e2v[j][1]];
      }
    }
  }

  long num_elems_lyot = faces_lyot.size();

  num_lyot = 0;
  for (long rowIdx = 0; rowIdx < num_elems_lyot; ++ rowIdx) if (faces_lyot[rowIdx].pupil) ++num_lyot;

  lyot_faces.resize(num_lyot); num_lyot = 0;
  for (long rowIdx = 0; rowIdx < num_elems_lyot; ++ rowIdx) if (faces_lyot[rowIdx].pupil) lyot_faces[num_lyot++] = rowIdx;

  printf("\ntotal number of lyot elements   = %d\n",num_lyot);fflush(stdout);
  printf("total number of deg of freedom  = %d\n",dof_tot_lyot);fflush(stdout);
}


void lyot::Initialize_Pupil(long num_nodes_pl, node *nodes_pl, long num_faces_pl, face *faces_pl, long num_pl, long *pl_faces,
                            long dof_tot_pl, dof_node *dof_nodes_pl, double *eigV)
{
  eig_Vec = eigV;

  num_nodes_pupil = num_nodes_pl;
  num_faces_pupil = num_faces_pl;
  nodes_pupil     = nodes_pl;
  faces_pupil     = faces_pl;

  num_pupil       = num_pl;
  pupil_faces     = pl_faces;

  dof_tot_pupil   = dof_tot_pl;
  dof_nodes_pupil = dof_nodes_pl;
}


void lyot::Initialize_Mask(long num_eig_calc, int mask_dim, long num_node_im, node *nodes_im, long num_face_im, face *faces_im, long num_im, long *im_faces,
                           long dof_tot_im, dof_node *dof_nodes_im, std::complex<double> *imageV, long maskNum, long dof_tot_mk, std::complex<double> * maskV, double maskSegLen)
{
  num_eig         = num_eig_calc;
  eigIdx          = num_eig_calc - 1;

  
  sln_mask        = maskV;
  mask_seg_len    = maskSegLen;
  num_mask        = maskNum;
  dof_tot_mask    = dof_tot_mk;

  num_nodes_image = num_node_im;
  num_faces_image = num_face_im;
  nodes_image     = nodes_im;
  faces_image     = faces_im;

  num_image       = num_im;
  image_faces     = im_faces;

  dof_tot_image   = dof_tot_im;
  dof_nodes_image = dof_nodes_im;

  image_Vec       = imageV;

  sln_lyot        = new std::complex<double>[dof_tot_lyot*num_eig];
  fieldVal        = new std::complex<double>[nodes_lyot.size()*num_eig];
}

/*
void lyot::Pupil_to_Lyot(std::string pupilDirName, std::vector<double> &eig_Val)
{
  double t1 = omp_get_wtime();

  long nodNum = nodes_lyot.size();

  long expNum = 1; // Number of export quantities

  float ** fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) fieldExp[ii] = new float [nodNum];

  printf("\ncalculating Lyot plane image from pupil: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      nym::Vector<double,3> splxSrc;   // simplex coordinate
      double                wtSrc;     // weights
      nym::Vector<double,3> rFld,rSrc; // field position vector
      std::vector<double>   jSfun;     // basis functions
      double                jacSrc;    // Jacobian
      double                eigenfunc; // eigen function
      double                kernel;    // kernel of integration
      long                  dof;

      eigenfunc = 0.0;
      rFld = nodes_lyot[inode].coords[0], nodes_lyot[inode].coords[1], nodes_lyot[inode].coords[2];

      for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

        long colIdx = pupil_faces[pupilRowIdx];

        for (long jj=0; jj<npqa; ++jj) {

          splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
          tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil,jacSrc);
          wtSrc = pqa.data(jj,3)*0.5*jacSrc;
          node_func_point(splxSrc, dim_node, jSfun);

          nym::Vector<double,3> r = rFld - rSrc;
          double dis = K0*sqrt(r(0)*r(0)+r(1)*r(1)+r(2)*r(2));

          if (dis < 1E-3) kernel = K0*K0/(4.0*M_PI);
          else            kernel = kernel_func(1,rFld,rSrc,K0);

          for (long nn=0; nn<dim_node; ++nn) {
            dof = dof_nodes_pupil[faces_pupil[colIdx].vertices[nn]].dofIdx;
            if (dof <= -1) {printf("\n\ndof error.\n\n");fflush(stdout);exit(1);}
            eigenfunc += jSfun[nn]*kernel*wtSrc*eig_Vec[dof*num_eig+eigIdx];
          }
        }
      }

      fieldVal[nodNum*eigIdx+inode] = std::complex<double>(eigenfunc / eigValue, 0.0);

      if (dof_nodes_lyot[inode].dof) {
        long dof_idx = dof_nodes_lyot[inode].dofIdx;
        sln_lyot[dof_idx*num_eig+eigIdx] = std::complex<double>(eigenfunc / eigValue, 0.0);
      }
    }
  }

  printf("\n\ntime for calculating Lyot plane image from pupil: %f.\n",omp_get_wtime()-t1);fflush(stdout);

}
*/

void lyot::Mask_to_Lyot(std::string pupilDirName, std::vector<double> &eig_Val)
{
  double t1 = omp_get_wtime();

  long nodNum = nodes_lyot.size();

  long expNum = 1; // Number of export quantities

  float ** fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) fieldExp[ii] = new float [nodNum];

  printf("\ncalculating Lyot plane image from mask: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,ZJ,nodNum,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      nym::Vector<double,3> splxSrc;  // simplex coordinate
      double                wtSrc;    // weights
      nym::Vector<double,3> rFld,    rSrc;     // position vector
      std::vector<double>   jSfun;    // testing and basis functions
      double                jacSrc;   // Jacobian
      std::vector<long>     pildofs(dim_node);

      rFld = nodes_lyot[inode].coords[0], nodes_lyot[inode].coords[1], nodes_lyot[inode].coords[2];

      std::complex<double> fourier = 0.0;
      for (long pIdx = 0; pIdx < num_image; ++ pIdx) {

        long cIdx = image_faces[pIdx];

        for (long j=0; j<dim_node; ++j) {
          pildofs[j] = dof_nodes_image[faces_image[cIdx].vertices[j]].dofIdx;
          if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
        }

        for (long jj=0; jj<npqc; ++jj) {

          splxSrc = pqc.data(jj,0), pqc.data(jj,1), pqc.data(jj,2);
          tri_trans(splxSrc.data(),rSrc,faces_image[cIdx],nodes_image,jacSrc);
          wtSrc = pqc.data(jj,3)*0.5*jacSrc;
          node_func_point(splxSrc, dim_node, jSfun);

          for (long nn=0; nn<dim_node; ++nn)
          {
            fourier += jSfun[nn]*image_Vec[pildofs[nn]*num_eig+eigIdx]*std::exp(ZJ*dot(rFld,rSrc))*wtSrc/(4.0*M_PI*M_PI);
          }
        }
      }

      fieldVal[nodNum*eigIdx+inode] = fourier;

      if (dof_nodes_lyot[inode].dof) {
        long dof_idx = dof_nodes_lyot[inode].dofIdx;
        sln_lyot[dof_idx*num_eig+eigIdx] = fourier;
      }
    }

    if (mask_opt != 0) { // 0: No Mask
      #pragma omp parallel for default(none) shared(std::cout,stdout,nodNum,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
      for (long inode = 0; inode < nodNum; ++ inode) {

        nym::Vector<double,3> splxSrc;  // simplex coordinate
        nym::Vector<double,2> splxMsk;
        double                wtSrc, wtMsk;    // weights
        nym::Vector<double,3> rFld, rSrc;     // position vector
        double                rMsk;
        std::vector<double>   jSfun, jMfun;    // testing and basis functions
        double                jacSrc, jacMsk;   // Jacobian
        std::vector<long>     maskdofs(dim_node_1D), coldofs(dim_node);;
        jMfun.resize(dim_node_1D);

        rFld = nodes_lyot[inode].coords[0], nodes_lyot[inode].coords[1], nodes_lyot[inode].coords[2];

        std::complex<double> fourier = 0.0;

        for (long pupilRowIdx = 0; pupilRowIdx < num_pupil; ++ pupilRowIdx) {

          long colIdx = pupil_faces[pupilRowIdx];

          for (long j=0; j<dim_node; ++j) {
            coldofs[j] = dof_nodes_pupil[faces_pupil[colIdx].vertices[j]].dofIdx;
            if (coldofs[j] < 0) {printf("\n\tpildofs[j] = %i", coldofs[j]);fflush(stdout);}
          }

          for (long jj=0; jj<npqa; ++jj) {

            splxSrc = pqa.data(jj,0), pqa.data(jj,1), pqa.data(jj,2);
            tri_trans(splxSrc.data(),rSrc,faces_pupil[colIdx],nodes_pupil,jacSrc);
            wtSrc = pqa.data(jj,3)*0.5*jacSrc;
            node_func_point(splxSrc, dim_node, jSfun);

            // =============================================================
            // Calculate the Hankel transform of mask
            std::complex<double> kernel = 0.0;
            for (long mIdx = 0; mIdx < num_mask; ++ mIdx) {

              for (long j=0; j<dim_node_1D; ++j) maskdofs[j] = mIdx + j;

              for (long kk=0; kk<nplb; ++kk) {

                splxMsk = plb.data(kk,0), 1.0-plb.data(kk,0);
                lin_trans_1D(splxMsk.data(),rMsk,mask_seg_len,mIdx,jacMsk);
                wtMsk = plb.data(kk,1)*jacMsk;
                for (long i=0; i<dim_node_1D; ++i) jMfun[i] = splxMsk[i];

                double besselFunc = kernel_func(0,rFld,rSrc,rMsk);

                // 0: No mask;
                // 1: flat-top mask;
                // 2: least-square optimized mask;
                // 3: Read mask result from file.
                double maskFun;
                if (mask_opt == 1) {
                  for (long nn=0; nn<dim_node_1D; ++nn)
                    kernel += jMfun[nn]*besselFunc*wtMsk;
                }
                else if (mask_opt == 2 || mask_opt == 3) {
                  for (long nn=0; nn<dim_node_1D; ++nn)
                    kernel += jMfun[nn]*sln_mask[eigIdx*dof_tot_mask+nn]*besselFunc*wtMsk;
                }
              }
            }
            // =============================================================

            for (long nn=0; nn<dim_node; ++nn)
              fourier += jSfun[nn]*eig_Vec[coldofs[nn]*num_eig+eigIdx]*kernel*wtSrc;
          }
        }

        fieldVal[nodNum*eigIdx+inode] -= fourier;

        if (dof_nodes_lyot[inode].dof) {
          long dof_idx = dof_nodes_lyot[inode].dofIdx;
          sln_lyot[dof_idx*num_eig+eigIdx] -= fourier;
        }
      }
    }

    //#pragma omp parallel for default(none) shared(nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    //for (long jj = 0; jj < nodNum; ++ jj) fieldExp[0][jj] = 0.0;

    #pragma omp parallel for default(none) shared(nodNum,eigIdx,fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {
      fieldExp[0][inode] = std::abs(fieldVal[nodNum*eigIdx+inode]);
    }

    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Lyot"); export_names[0] = export_name_strings[0].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    std::string fileName = pupilDirName + "/Lyot_" + f_str;

    std::cout << nodes_lyot.size() << " - size of lyot nodes, " << faces_lyot.size() << " - size of lyot faces" << endl;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_lyot.data(), nodes_lyot.size(),
                                  faces_lyot.data(), faces_lyot.size(), export_names.data(), fieldExp, expNum);

  }

  printf("\n\ntime for calculating Lyot plane image from mask: %f.\n",omp_get_wtime()-t1);fflush(stdout);

}


void lyot::Mask_to_Lyot_2D(std::string pupilDirName, std::vector<double> &eig_Val)
{
  printf("\nstart inverse Fourier transform of the mask plane image...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  long nodNum = nodes_lyot.size();

  long expNum = 1; // Number of export quantities

  float ** fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) fieldExp[ii] = new float [nodNum];

  printf("\nexporting Lyot plane image: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,ZJ,nodNum,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      nym::Vector<double,3> splxSrc;  // simplex coordinate
      double                wtSrc;    // weights
      nym::Vector<double,3> rFld,    rSrc;     // position vector
      std::vector<double>   jSfun;    // testing and basis functions
      double                jacSrc;   // Jacobian
      std::vector<long>     pildofs(dim_node);

      rFld = nodes_lyot[inode].coords[0], nodes_lyot[inode].coords[1], nodes_lyot[inode].coords[2];

      std::complex<double> fourier = 0.0;
      for (long pIdx = 0; pIdx < num_image; ++ pIdx) {

        long cIdx = image_faces[pIdx];

        for (long j=0; j<dim_node; ++j) {
          pildofs[j] = dof_nodes_image[faces_image[cIdx].vertices[j]].dofIdx;
          if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
        }

        for (long jj=0; jj<npqc; ++jj) {

          splxSrc = pqc.data(jj,0), pqc.data(jj,1), pqc.data(jj,2);
          tri_trans(splxSrc.data(),rSrc,faces_image[cIdx],nodes_image,jacSrc);
          wtSrc = pqc.data(jj,3)*0.5*jacSrc;
          node_func_point(splxSrc, dim_node, jSfun);

          std::complex<double> maskFun = 1.0;

          // 0: No mask;
          // 1: flat-top mask;
          // 2: least-square optimized mask;
          // 3: Read mask result from file.
          if (faces_image[cIdx].domain_id==1) {
            if (mask_opt == 1) {
              maskFun = 0.0;
            }
            else if (mask_opt == 2 || mask_opt == 3) {
              double rho  = sqrt(rSrc[0]*rSrc[0]+rSrc[1]*rSrc[1]+rSrc[2]*rSrc[2]);
              long   mIdx = long(rho/mask_seg_len);
              double x    = rho/mask_seg_len - double(mIdx);
              std::complex<double> msk  = sln_mask[eigIdx*dof_tot_mask+mIdx]*(1.0-x) + sln_mask[eigIdx*dof_tot_mask+mIdx+1]*x;
              maskFun     = 1.0 - msk;
            }
          }

          for (long nn=0; nn<dim_node; ++nn)
          {
            fourier += jSfun[nn]*image_Vec[pildofs[nn]*num_eig+eigIdx]*std::exp(ZJ*dot(rFld,rSrc))*wtSrc*maskFun/(4.0*M_PI*M_PI);
          }
        }
      }

      fieldVal[nodNum*eigIdx+inode] = fourier;

      if (dof_nodes_lyot[inode].dof) {
        long dof_idx = dof_nodes_lyot[inode].dofIdx;
        sln_lyot[dof_idx*num_eig+eigIdx] = fourier;
      }
    }

    //#pragma omp parallel for default(none) shared(nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    //for (long jj = 0; jj < nodNum; ++ jj) fieldExp[0][jj] = 0.0;

    #pragma omp parallel for default(none) shared(nodNum,eigIdx,fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {
      fieldExp[0][inode] = std::abs(fieldVal[nodNum*eigIdx+inode]);
    }

    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Lyot"); export_names[0] = export_name_strings[0].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    std::string fileName = pupilDirName + "/Lyot_" + f_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_lyot.data(), nodes_lyot.size(),
                                  faces_lyot.data(), faces_lyot.size(), export_names.data(), fieldExp, expNum);

  }

  printf("\n\ntime for exporting Lyot plane image: %f.\n",omp_get_wtime()-t1);fflush(stdout);

}


void lyot::Finalize()
{
  delete [] sln_lyot;
}
