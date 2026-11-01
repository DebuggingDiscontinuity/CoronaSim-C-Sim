
#include "env_vars.h"
#include "params.h"
#include "pupil.h"
#include "mask.h"
#include "lyot.h"
#include "camera.h"



int main(int argc, char **argv)
{
  //Test_Bessel();

  double t0 = omp_get_wtime();

  printf("\nNumber of threads = %i\n",maxNumThreads);fflush(stdout);

  std::vector<std::string> all_args(argv,argv+argc); // read all commands

  params ps;
  ps.readParameters("solver.ini");

  //if (all_args.size()>1) {
  //  std::istringstream iss(all_args[1]);
  //  iss >> k0;
  //  ps.k = k0;
  //}

  ps.disp();

  // Solve for focal plane mask only, or pupil-mask co-design
  if ( ps.task_opt == 2 || ps.task_opt == 3 ) ps.numbr_eigenvalues = 1;
  long num_eig_calc = ps.numbr_eigenvalues;

  pupil  pl;
  mask   mk;
  lyot   lt;
  camera ca;

  printf("\nInitializing all planes...\n");fflush(stdout);
  pl.Initialize(&ps);
  mk.Initialize(&ps);
  lt.Initialize(&ps);
  //ca.Initialize(&ps);

  printf("\nNumbering all DoFs...\n");fflush(stdout);
  pl.Number_DoFs(num_eig_calc);
  mk.Number_DoFs(num_eig_calc);
  //lt.Number_DoFs(pl.nodes_pupil,pl.faces_pupil);
  lt.Number_DoFs();
  //ca.Number_DoFs();

  // Task type:
  // 1: Solve for pupil apodization, assuming mask = 1
  // 2: Solve for focal plane mask, assuming pupil = 1
  // 3: Iterative solution for pupil and mask

  printf("\nSolving design Problems...\n");fflush(stdout);
  if ( ps.task_opt == 1 || ps.task_opt == 3 ) { 

    pl.Matrix_Assembly();
    pl.Pupil_Solve();

    if (ps.sensitivity_analysis) pl.Sensitivity();

    if (ps.vtk_out) {
      pl.VTK_export(0);
      if (ps.pupil_spectral) mk.Pupil_to_Mask(pl.pupilDirName, pl.eig_Val);  // Fourier Transform
    }

   

    if ( ps.task_opt == 1 ) { 
      if (ps.scatter_out == 1) pl.Scatter_Output();
    }
  }

  if ( ps.task_opt == 2 || ps.task_opt == 3 ) {

    // Solve for focal plane mask, assuming pupil = 1
    if ( ps.task_opt == 2 ) {
      pl.eig_Vec.assign(pl.dof_tot_pupil*num_eig_calc,1.0);
      pl.eig_Val.assign(pl.dof_tot_pupil,0.0);
    }

    mk.Initialize_Pupil(num_eig_calc, pl.nodes_pupil.data(), pl.faces_pupil.data(),
                        pl.num_pupil, pl.pupil_faces.data(), pl.dof_tot_pupil, pl.dof_tot_lyot,
                        pl.dof_nodes_pupil.data(), pl.eig_Vec.data());
    mk.Allocate_Memory();

    // 0: No mask;
    // 1: flat-top mask;
    // 2: least-square optimized mask;
    // 3: Read mask result from file.
    if ( ps.mask_opt == 1 ) {
      if      (ps.mask_dim == 0) // 1.5-D mask problem in k
      {
        delete [] mk.mat_mask_1Dk;
        delete [] mk.rhs_mask_1Dk;
        for (long i = 0; i < mk.ld_mask*mk.dof_tot_mask; ++i) mk.sln_mask_1Dk[i] = 1.0;
      }
      else if (ps.mask_dim == 1) // 1.5-D mask problem in phi
      {
        delete [] mk.mat_mask_1Dphi;
        delete [] mk.rhs_mask_1Dphi;
        for (long i = 0; i < mk.ld_mask*mk.dof_tot_mask; ++i) mk.sln_mask_1Dphi[i] = 1.0;
      }
      else if (ps.mask_dim == 2) // 2-D mask problem
      {
        delete [] mk.mat_mask;
        delete [] mk.rhs_mask;
        for (long i = 0; i < mk.dof_tot_mask; ++i) mk.sln_mask[i] = 1.0;
      }

      if (ps.scatter_out == 1) pl.Scatter_Output();
    }

    else if ( ps.mask_opt == 2 ) {

      if (ps.mask_point_match == 0) { // Galerkin Test
        for (long eigIdx = num_eig_calc-1; eigIdx >= 0; -- eigIdx) {
        
          printf("\nSolve for mask %i/%i, ", num_eig_calc-eigIdx,num_eig_calc);fflush(stdout);
        
          if      (mk.mask_dim == 0) // 1.5-D mask problem in k
            mk.Matrix_Assembly_1D_k(eigIdx);
          else if (mk.mask_dim == 1) // 1.5-D mask problem in phi
            mk.Matrix_Assembly_1D_phi(eigIdx);
          else if (mk.mask_dim == 2) // 2-D mask problem
            mk.Matrix_Assembly_2D();
        
          if (mk.ls_method == 3) // Gauss-Newton
            mk.Mask_GN_Solve();
          else
            mk.Mask_LS_Solve(pl.pupilDirName, eigIdx);
        
        }
        if (ps.vtk_out) mk.VTK_export(0);
        
        // ====================================
        // Mask rho only
        if (ps.scatter_out == 1) mk.Scatter_Output(pl.faces_pupil.size(), pl.nodes_pupil.size(), pl.eig_Val);
        // ====================================
      }

      else { // Point Matching
        for (long eigIdx = num_eig_calc-1; eigIdx >= 0; -- eigIdx) {
        
          printf("\nSolve for mask %i/%i, ", num_eig_calc-eigIdx,num_eig_calc);fflush(stdout);
        
          if      (mk.mask_dim == 0) // 1.5-D mask problem in k
          {
            if(mk.complex_opt) mk.Assemble_Solve_Output_Complex_1D_k(pl.pupilDirName, eigIdx, pl.faces_pupil.size(), pl.nodes_pupil.size(), pl.eig_Val);
            else mk.Assemble_Solve_Output_1D_k(pl.pupilDirName, eigIdx, pl.faces_pupil.size(), pl.nodes_pupil.size(), pl.eig_Val);
            // Calculate throughput
            if (ps.throughput == 1) mk.Calculate_Throughput_1D_k(pl.pupilDirName, eigIdx, pl.faces_pupil.size(), pl.nodes_pupil.size(), pl.eig_Val);
          }
          else if (mk.mask_dim == 1) // 1.5-D mask problem in phi
          if(mk.complex_opt) mk.Assemble_Solve_Output_alglib_1D_phi(pl.pupilDirName, eigIdx, pl.faces_pupil.size(), pl.nodes_pupil.size(), pl.eig_Val);
            else mk.Assemble_Solve_Output_1D_phi(pl.pupilDirName, eigIdx, pl.faces_pupil.size(), pl.nodes_pupil.size(), pl.eig_Val);
            //mk.Matrix_Assembly_1D_phi(eigIdx);
          else if (mk.mask_dim == 2) // 2-D mask problem
          {}
            //mk.Matrix_Assembly_2D();

        }
        if (ps.vtk_out) mk.VTK_export(0);
      }

    }

    else if ( ps.mask_opt == 3 ) {
      mk.Read_1D_k(pl.pupilDirName, mk.ls_rcond);
      /*
      std::string dirTmp = "Read_Test";
      struct stat myStat;
      if(stat(dirTmp.c_str(), &myStat) != 0)
      {
        if (((myStat.st_mode) & S_IFMT) == S_IFDIR)
        {} //dirTmp is present
        else
        {
          mkdir(dirTmp.c_str(), S_IRWXU|S_IRWXG|S_IROTH|S_IXOTH);
        }
      }
      mk.Write_1D_k(dirTmp, mk.ls_rcond);
      */
    }

  }

 // printf("\nProgram Coronagraph Completed.\n");fflush(stdout);
  //printf("\ntotal time: %f.\n",omp_get_wtime()-t0);fflush(stdout);
  //return 0;


  //mk.Initialize_Lyot(lt.nodes_lyot.size(), lt.nodes_lyot.data(),
  //                   lt.faces_lyot.size(), lt.faces_lyot.data(),
  //                   lt.num_lyot, lt.lyot_faces.data(), lt.dof_tot_lyot,
  //                   lt.dof_nodes_lyot.data(), lt.sln_lyot);

//   if (mk.mask_dim == 0) // 1.5-D mask problem in k
//       {lt.Initialize_Mask(num_eig_calc, mk.mask_dim,
//                          mk.nodes_mask.size(), mk.nodes_mask.data(),
//                          mk.faces_mask.size(), mk.faces_mask.data(),
//                          mk.num_mask_eval, mk.mask_faces.data(), mk.dof_tot_mask_eval,
//                          mk.dof_nodes_mask_eval.data(), mk.sln_mask_eval,
//                          mk.num_mask, mk.dof_tot_mask, mk.sln_mask_1Dk, mk.mask_seg_len);}
  //if (mk.mask_dim == 1) // 1.5-D mask problem in phi
  // why is this only for phi? 
    //  {
    lt.Initialize_Mask(num_eig_calc, mk.mask_dim, 
                         mk.nodes_mask.size(), mk.nodes_mask.data(),
                         mk.faces_mask.size(), mk.faces_mask.data(),
                         mk.num_mask_eval, mk.mask_faces.data(), mk.dof_tot_mask_eval,
                         mk.dof_nodes_mask_eval.data(), mk.sln_mask_eval,
                         mk.num_mask, mk.dof_tot_mask, mk.sln_mask_1Dphi, mk.mask_seg_len);
                        //}
//   else if (mk.mask_dim == 2) // 2-D mask problem
//       {lt.Initialize_Mask(num_eig_calc,
//                          mk.nodes_mask.size(), mk.nodes_mask.data(),
//                          mk.faces_mask.size(), mk.faces_mask.data(),
//                          mk.num_mask_eval, mk.mask_faces.data(), mk.dof_tot_mask_eval,
//                          mk.dof_nodes_mask_eval.data(), mk.sln_mask_eval,
//                          mk.num_mask, mk.dof_tot_mask, mk.sln_mask_2D, mk.mask_seg_len);}

  //lt.Pupil_to_Lyot(pl.pupilDirName, pl.eig_Val);

  // 2D Inverse Fourier
  //lt.Mask_to_Lyot_2D(pl.pupilDirName, pl.eig_Val);  // Inverse Fourier Transform

  // 2D-1D Hybrid
  lt.Initialize_Pupil(pl.nodes_pupil.size(), pl.nodes_pupil.data(),
                      pl.faces_pupil.size(), pl.faces_pupil.data(),
                      pl.num_pupil, pl.pupil_faces.data(), pl.dof_tot_pupil,
                      pl.dof_nodes_pupil.data(), pl.eig_Vec.data());
  lt.Mask_to_Lyot(pl.pupilDirName, pl.eig_Val);  // Inverse Fourier Transform


  ca.Initialize_Lyot(num_eig_calc, lt.nodes_lyot.size(), lt.nodes_lyot.data(),
                     lt.faces_lyot.size(), lt.faces_lyot.data(),
                     lt.num_lyot, lt.lyot_faces.data(), lt.dof_tot_lyot,
                     lt.dof_nodes_lyot.data(), lt.sln_lyot);

  ca.Lyot_to_Camera(pl.pupilDirName, pl.eig_Val);  // Fourier Transform


  pl.Finalize();
  mk.Finalize();
  lt.Finalize();
  ca.Finalize();

  printf("\nProgram Coronagraph Completed.\n");fflush(stdout);
  printf("\ntotal time: %f.\n",omp_get_wtime()-t0);fflush(stdout);
  return 0;



  /*
  pl.Update_Mask(mk.num_mask, mk.dof_tot_mask, mk.mask_seg_len, mk.sln_mask_1Dk, mk.ld_mask);

  long kappa[10] = {1, 2, 3, 4, 5, 7, 9, 11, 13, 15};
  //for (int idx = 1; idx <= mk.ld_mask; idx+=2) {
  for (int ii = 0; ii < 10; ++ii) {
    long idx = kappa[ii];
    printf("\n**************************************\n"); fflush(stdout);
    printf("\nkappa = 10^(%2i)\n", idx); fflush(stdout);
    printf("\n**************************************\n"); fflush(stdout);
    pl.Update_Assembly(idx);
    pl.Pupil_Solve();
    if (ps.vtk_out) pl.VTK_export(idx);
  }

  pl.Finalize();
  mk.Finalize();


  printf("\nProgram Coronagraph Completed.\n");fflush(stdout);
  printf("\ntotal time: %f.\n",omp_get_wtime()-t0);fflush(stdout);

  return 0;
  */
}


