#include "camera.h"

void camera::Initialize(params * ps)
{
  param = ps;

  lyot_size      = param->lyot_size;
  basis_order    = param->basis_order;
  K0             = param->K0;
  K1             = param->K1;
  dim_tran       = param->dim_tran;

  camera_file   = param->camera_file;
  //camera_region.assign(1,1);
  camera_region.resize(5); for (int ii=0;ii<5;++ii) camera_region[ii]=ii+1;
  //main_pre(camera_file, nodes_camera, faces_camera, domainId_camera, dim_tran, camera_region, camera_region);


  // Setup Output Folder
  /*
  cameraDirName = "VTK_Camera";
  struct stat myStat;
  if(stat(cameraDirName.c_str(), &myStat) != 0)
  {
    if (((myStat.st_mode) & S_IFMT) == S_IFDIR)
    {} //cameraDirName is present
    else
    {
      mkdir(cameraDirName.c_str(), S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH);
    }
  }
  */

}


void camera::Number_DoFs()
{
  printf("\ninitializing camera dofs ...\n");fflush(stdout);

  dof_nodes_camera.resize(nodes_camera.size());
  for (long i=0; i<nodes_camera.size(); ++i) {
    dof_nodes_camera[i].dof         = false;
    dof_nodes_camera[i].dofIdx      = -1;
    dof_nodes_camera[i].vertices[0] = -1;
    dof_nodes_camera[i].vertices[1] = -1;
  }

  dof_tot_camera = 0;

  // assign dofs
  for (long i = 0; i < faces_camera.size(); ++ i) {
    if (faces_camera[i].pupil) {
      for (long j = 0; j < 3; ++ j) {
        long gl_node = faces_camera[i].vertices[j];
        if (!dof_nodes_camera[gl_node].dof) {
          dof_nodes_camera[gl_node].dof    = true;
          dof_nodes_camera[gl_node].dofIdx = dof_tot_camera++;
        }

        gl_node = faces_camera[i].edge_midnodes[j];
        dof_nodes_camera[gl_node].vertices[0] = faces_camera[i].vertices[t_e2v[j][0]];
        dof_nodes_camera[gl_node].vertices[1] = faces_camera[i].vertices[t_e2v[j][1]];
      }
    }
  }

  long num_elems_camera = faces_camera.size();

  num_camera = 0;
  for (long rowIdx = 0; rowIdx < num_elems_camera; ++ rowIdx) if (faces_camera[rowIdx].pupil) ++num_camera;

  camera_faces.resize(num_camera); num_camera = 0;
  for (long rowIdx = 0; rowIdx < num_elems_camera; ++ rowIdx) if (faces_camera[rowIdx].pupil) camera_faces[num_camera++] = rowIdx;

  printf("\ntotal number of camera elements = %d\n",num_camera);fflush(stdout);
  printf("total number of deg of freedom  = %d\n",dof_tot_camera);fflush(stdout);
}


void camera::Initialize_Lyot(long num_eig_calc, long num_node_lt, node *nodes_lt, long num_face_lt, face *faces_lt, long num_lt, long *lt_faces,
                             long dof_tot_lt, dof_node *dof_nodes_lt, std::complex<double> *eigV)
{
  num_eig = num_eig_calc;
  eigIdx  = num_eig_calc - 1;
  eig_Vec = eigV;

  num_nodes_lyot = num_node_lt;
  num_faces_lyot = num_face_lt;
  nodes_lyot     = nodes_lt;
  faces_lyot     = faces_lt;

  num_lyot       = num_lt;
  lyot_faces     = lt_faces;

  dof_tot_lyot   = dof_tot_lt;
  dof_nodes_lyot = dof_nodes_lt;

  //sln_camera       = new std::complex<double>[dof_tot_camera*num_eig];
}

void camera::Lyot_to_Camera(std::string pupilDirName, std::vector<double> &eig_Val)
{
  printf("\nstart Fourier transform of the camera plane image...\n\n");fflush(stdout);

  double t1 = omp_get_wtime();

  long nodNum = nodes_camera.size();

  long expNum = 1; // Number of export quantities
  float ** fieldExp = new float * [expNum];
  for (long ii = 0; ii < expNum; ++ ii) fieldExp[ii] = new float [nodNum];

  printf("\nexporting Camera plane image: ");fflush(stdout);

  for (long eigIdx = num_eig-1; eigIdx >= 0; -- eigIdx) {

    printf("%i/%i, ", num_eig-eigIdx,num_eig);fflush(stdout);

    #pragma omp parallel for default(none) shared(nodNum, fieldExp) schedule(guided) num_threads(maxNumThreads)
    for (long jj = 0; jj < nodNum; ++ jj) fieldExp[0][jj] = 0.0;

    double eigValue = eig_Val[eigIdx];

    #pragma omp parallel for default(none) shared(std::cout,stdout,ZJ,nodNum,fieldExp,eigIdx,eigValue) schedule(guided) num_threads(maxNumThreads)
    for (long inode = 0; inode < nodNum; ++ inode) {

      nym::Vector<double,3> splxSrc;  // simplex coordinate
      double                wtSrc;    // weights
      nym::Vector<double,3> rFld,    rSrc;     // position vector
      std::vector<double>   jSfun;    // testing and basis functions
      double                jacSrc;   // Jacobian
      std::vector<long>     pildofs(dim_node);

      rFld = nodes_camera[inode].coords[0], nodes_camera[inode].coords[1], nodes_camera[inode].coords[2];

      std::complex<double> fourier = 0.0;
      for (long pIdx = 0; pIdx < num_lyot; ++ pIdx) {

        long cIdx = lyot_faces[pIdx];

        for (long j=0; j<dim_node; ++j) {
          pildofs[j] = dof_nodes_lyot[faces_lyot[cIdx].vertices[j]].dofIdx;
          if (pildofs[j] < 0) {printf("\n\tpildofs[j] = %i", pildofs[j]);fflush(stdout);}
        }

        for (long jj=0; jj<npqc; ++jj) {

          splxSrc = pqc.data(jj,0), pqc.data(jj,1), pqc.data(jj,2);
          tri_trans(splxSrc.data(),rSrc,faces_lyot[cIdx],nodes_lyot,jacSrc);
          wtSrc = pqc.data(jj,3)*0.5*jacSrc;
          node_func_point(splxSrc, dim_node, jSfun);

          double lyotFun = 1.0;
          if ( sqrt(rSrc[0]*rSrc[0]+rSrc[1]*rSrc[1]+rSrc[2]*rSrc[2]) >= lyot_size ) lyotFun = 0.0;

          for (long nn=0; nn<dim_node; ++nn)
          {
            fourier += jSfun[nn]*eig_Vec[pildofs[nn]*num_eig+eigIdx]*std::exp(-ZJ*dot(rFld,rSrc))*wtSrc*lyotFun;
          }
        }
      }

      //fieldExp[0][inode] = std::norm(fourier);
      fieldExp[0][inode] = std::abs(fourier);

    }

    std::vector< const char* > export_names;
    std::vector< std::string > export_name_strings;
    export_names.resize(expNum);
    export_name_strings.resize(expNum);
    export_name_strings[0] = ("Camera"); export_names[0] = export_name_strings[0].c_str();

    std::stringstream f_ss;
    f_ss << num_eig-eigIdx; // starts from 1
    std::string f_str(f_ss.str());

    std::string fileName = pupilDirName + "/Camera_" + f_str;

    vtkOut.XMLDensityOutHighOrder(true, fileName.c_str(), eigValue, nodes_camera.data(), nodes_camera.size(),
                                  faces_camera.data(), faces_camera.size(), export_names.data(), fieldExp, expNum);

  }

  printf("\n\ntime for exporting Camera plane image: %f.\n",omp_get_wtime()-t1);fflush(stdout);

}


void camera::Finalize()
{
  //delete [] sln_camera;
}
