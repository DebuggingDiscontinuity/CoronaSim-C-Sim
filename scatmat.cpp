#include <cstdlib>
#include <complex>
#include <string>
#include <vector>
#include <iostream>
#include <stdio.h>
#include <memory.h>
#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <omp.h>
#include "env_vars.h"
#include "array.h"
#include "tinymat.h"
#include "tinyvec.h"
#include "quadrature.h"
#include "mkl.h"
#include "solver.h"
#include "subs.h"
#include "basis.h"
#include "mesh.h"
#include "dof.h"
#include "simplex.h"

// E^inc (uniary) and H^inc, towards origin
void plane_wave_point_eval(const double alpha, const double k0, double theta_dir, double phi_dir, nym::Vector<double, 3> & xyz,
    nym::Vector<std::complex<double>, 3> & efield, nym::Vector<std::complex<double>, 3> &hfield)
{
  nym::Vector<double, 3> hat_theta, hat_phi, k0_vec, unit_k0_vec;
  unit_vectors_sph(theta_dir, phi_dir, hat_theta, hat_phi, k0_vec);
  k0_vec = -k0_vec;
  unit_k0_vec = k0_vec;
  k0_vec = k0*k0_vec;
  //efield = (sin(alpha)*hat_theta + cos(alpha)*hat_phi)*exp(-ZJ*dot(k0_vec, xyz));
  efield = (sin(alpha)*hat_theta - cos(alpha)*hat_phi)*exp(-ZJ*dot(k0_vec, xyz)); // learn from pc
  hfield = cross(unit_k0_vec, efield) / eta0;
}

void volu_mat_curl(const long dim,element &elem, node *nodes, edge *edges, const long curl_power, double *mat)
{
  // 11, 24
  static const long npq = 46; // up to 3rd
  tet_rule<npq> pq;

  double vol = 0;
  for (long i=0; i<dim*dim; ++i) mat[i] = 0.0;
  const double volu_unit = 1.0 / 6.0;
  for (long i = 0; i < npq; ++i) {
    nym::Vector<double, 4> splx;
    splx = pq.data(i, 0), pq.data(i, 1), pq.data(i, 2), pq.data(i, 3);
    double weight = pq.data(i,4)*volu_unit;
    vol += weight*6;

    nym::Vector<double, 3> xyz;
    double volu_trans;
    nym::Vector<nym::Vector<double,3>,4> grad;
    std::vector<nym::Vector<double,3> > fs;
    tet_trans(splx.data(),xyz,elem,nodes,volu_trans,grad);
    elem_func_point(splx,dim,curl_power,grad,fs);

    for (long j = 0; j < dim; ++j) {
      for (long k = 0; k < dim; ++k) {
        mat[j*dim+k] += weight*volu_trans*dot(fs[j],fs[k]);
      }
    }
  }
  //printf("%15.15f\n",vol);
}

// scalar green's function
std::complex<double> gnfn(double k0, nym::Vector<double,3> &r1, nym::Vector<double,3> &r2)
{
  nym::Vector<double,3> r(r1-r2);
  double dis = sqrt(dot(r,r));
  return exp(-ZJ*k0*dis)/(4.0*M_PI*dis);
}

void test_div(long be_face,long dim, nym::Array<double,2> &obs_pq,nym::Array<double,2> &sim_pq,
    nym::Array<nym::Vector<std::complex<double>,3>,2> &vfs,nym::Array<std::complex<double>,2> &vfs2,
    face_be *faces_be, element *elms, node *nodes)
{
  long ielem = faces_be[be_face].elem_num_fe;
  long local_face = faces_be[be_face].elem_face_fe;
  long facenodes[3];
  for (long i=0; i<3; ++i) facenodes[i] = f2v[local_face][i];
  const long npq = 13; // default 13
  vfs = ZZERO;
  vfs2 = ZZERO;
  tri_rule<npq> pq; // 13 points
  for(long iquad = 0; iquad<npq; ++iquad) {
    nym::Vector<double,4> simp_c;
    simp_c = 0;
    for (long i=0; i<3; ++i) {
      simp_c(facenodes[i]) = pq.data(iquad,i);
      sim_pq(iquad,i) = pq.data(iquad,i);
    }
    double quadweight = pq.data(iquad,3);
    nym::Vector<double, 3> xyz,normal,r2;
    double volu_trans,surf_trans;
    nym::Vector<nym::Vector<double,3>,4> grad;
    std::vector<nym::Vector<double,3> > fs;
    std::vector<double> divs;
    tet_trans(simp_c.data(),xyz,elms[ielem],nodes,volu_trans,grad);
    calc_diff_area_face(local_face,grad,volu_trans,surf_trans);
    face_func_point(local_face,simp_c,dim,grad,fs,divs,normal);
    for (long i=0; i<3; ++i) obs_pq(iquad,i) = xyz(i);
    for (long i=0; i<dim; ++i) {
      vfs(iquad,i) += 0.5*quadweight*surf_trans*fs[i];
      vfs2(iquad,i) += 0.5*quadweight*surf_trans*divs[i];
    }
  }
}

void sing_duffy(long ielem,long local_face,long dim, double k0,nym::Vector<double,3> &obs_xyz,nym::Vector<double,3> &obs_sim,
    nym::Array<nym::Vector<std::complex<double>,3>,1> &vfs,nym::Array<std::complex<double>,1> &vfs2,
    face_be *faces_be, element *elms, node *nodes)
{
  std::vector<nym::Matrix<double,3,2> > tri_vertices(3);

  tri_vertices[0] = 0.0, 0.0,
    1.0, 0.0,
    obs_sim(0),obs_sim(1);
  tri_vertices[1] = 1.0, 0.0,
    0.0, 1.0,
    obs_sim(0),obs_sim(1);
  tri_vertices[2] = 0.0, 1.0,
    0.0, 0.0,
    obs_sim(0),obs_sim(1);

  long facenodes[3];
  for (long i=0; i<3; ++i) facenodes[i] = f2v[local_face][i];

  nym::Vector<double,4> simp_c;
  simp_c = 0;

  nym::Matrix<double,2,2> jmat;
  vfs = ZZERO;
  vfs2 = ZZERO;

  const long NPQ=3; // default 3, 2*n-1 precison
  const long npq = NPQ*NPQ;
  qud2_rule<NPQ> pq; // 9 points
  for(long itri = 0; itri<3; ++itri) {
    for(long iquad = 0; iquad<npq; ++iquad) {
      double qp[] = {pq.data(iquad,0), pq.data(iquad,1)};
      double quadweight = pq.data(iquad,2);
      double tp[2];
      for (long i=0; i<2; ++i) {
        tp[i] = qp[0]*tri_vertices[itri](2,i) + qp[1]*(1.0-qp[0])*tri_vertices[itri](0,i) + (1.0-qp[1])*(1.0-qp[0])*tri_vertices[itri](1,i);
        jmat(0,i) = tri_vertices[itri](2,i) - qp[1]*tri_vertices[itri](0,i) - (1.0-qp[1])*tri_vertices[itri](1,i);
        jmat(1,i) = (1.0-qp[0])*tri_vertices[itri](0,i) - (1.0-qp[0])*tri_vertices[itri](1,i);
      }

      double delta_surf = fabs(jmat(0,0)*jmat(1,1) - jmat(0,1)*jmat(1,0));
      double simp_tri3 = 1.0 - tp[0] - tp[1];
      simp_c(facenodes[0]) = tp[0];
      simp_c(facenodes[1]) = tp[1];
      simp_c(facenodes[2]) = simp_tri3;

      nym::Vector<double, 3> xyz,normal,r2;
      double volu_trans,surf_trans;
      nym::Vector<nym::Vector<double,3>,4> grad;
      std::vector<nym::Vector<double,3> > fs;
      std::vector<double> divs;
      tet_trans(simp_c.data(),xyz,elms[ielem],nodes,volu_trans,grad);
      calc_diff_area_face(local_face,grad,volu_trans,surf_trans);
      face_func_point(local_face,simp_c,dim,grad,fs,divs,normal);

      std::complex<double> g0 = gnfn(k0,xyz,obs_xyz);

      for (long i=0; i<dim; ++i) {
        vfs(i) += quadweight*delta_surf*surf_trans*g0*fs[i];
        vfs2(i) += quadweight*delta_surf*surf_trans*g0*divs[i];
      }
    }
  }
}

void face_vec_plane_wave_inc(const long dim,const long local_face, double alpha, double k0, double theta_dir, double phi_dir,
    element &elem, node *nodes, edge *edges, std::complex<double> *e_vec, std::complex<double> *h_vec)
{
  nym::Vector<double, 4> splx;
  splx = 0.0;
  nym::Vector<long, 3> facenodes, faceedges;
  facenodes = f2v[local_face][0], f2v[local_face][1], f2v[local_face][2];
  faceedges = f2e[local_face][0], f2e[local_face][1], f2e[local_face][2];
  for (long i=0; i<dim; ++i) {
    e_vec[i] = std::complex<double>(0.0, 0.0);
    h_vec[i] = std::complex<double>(0.0, 0.0);
  }

  const long npq = 13;
  tri_rule<npq> pq;
  for (long i = 0; i < npq; ++i) {
    splx = 0.0;
    for (long j = 0; j < 3; ++j) splx(facenodes(j)) = pq.data(i, j);
    const double weight = 0.5*pq.data(i, 3); // we already put 0.5 here
    nym::Vector<double, 3> xyz;
    double volu_trans, surf_trans;

    nym::Vector<double, 3> normal;
    nym::Vector<nym::Vector<double,3>, 4> grad;
    std::vector<nym::Vector<double,3> > funcs;
    std::vector<double> divs;
    tet_trans(splx.data(),xyz,elem,nodes,volu_trans,grad);
    calc_diff_area_face(local_face,grad,volu_trans,surf_trans);
    face_func_point(local_face,splx,dim,grad,funcs,divs,normal);

    nym::Vector<std::complex<double>, 3> efield, hfield;
    plane_wave_point_eval(alpha, k0, theta_dir, phi_dir, xyz, efield, hfield);
    efield = cross(normal, efield);
    for (long j = 0; j < dim; ++j) {
      e_vec[j] += weight*surf_trans*dot(funcs[j],efield);
      h_vec[j] += weight*surf_trans*dot(funcs[j],hfield);
    }
  }
}

// this is only used in FEBI, we do not need to consider this. DONE, OK
void gen_rhs(const double alpha, const double k0, const double theta_dir, const double phi_dir,
    const long rot_order,const long grad_order,
    std::vector<element> &elems,
    std::vector<face> &faces,
    std::vector<edge> &edges,
    std::vector<node> &nodes,
    std::vector<dof_edge> &dof_edges,
    std::vector<dof_face> &dof_faces,
    std::vector<dof_volu> &dof_volus,
    nym::Array<std::complex<double>,1> &rhs)
{
  rhs = std::complex<double>(0.0,0.0);
  long dim = max_dim_face(rot_order, grad_order);

  for (long i=0; i<elems.size(); ++i) {
    for (long local_face = 0; local_face < 4; ++local_face) {
      if (!faces[elems[i].faces[local_face]].abc) continue;
      nym::Array<std::complex<double>,1> e_vec(dim), h_vec(dim);
      face_vec_plane_wave_inc(dim,local_face,alpha,k0,theta_dir,phi_dir,elems[i],nodes.data(),edges.data(),e_vec.data(),h_vec.data());

      e_vec *= std::complex<double>(0,k0);
      h_vec *= std::complex<double>(0,-k0*eta0);

      for (long j=0; j<dim; ++j) {
        long local_tet_dof = local_tri_to_local_tet_index(local_face,j);
        long dof = local_to_global_dof_tet(elems[i],dof_edges.data(),dof_faces.data(),dof_volus.data(),local_tet_dof,i);
        if (dof <= -1) continue;
#ifdef __BI_BC__
        rhs(dof) += 2.0*h_vec(j); // BI
#else
        rhs(dof) += e_vec(j) + h_vec(j); // ABC
#endif
      }
    }
  }
}

// this is only used in FEBI, we do not need to consider this. DONE, OK
void calc_rcs_abc_no_2(const double alpha, const double theta_dir, const double phi_dir,
    const long ipol,nym::Array<double,3> &rcs,nym::Array<double,3> &rcs2,
    const double k0,const long rot_order,const long grad_order,
    std::vector<element> &elems,std::vector<face> &faces,std::vector<node> &nodes,
    std::vector<dof_edge> &dof_edges,std::vector<dof_face> &dof_faces,std::vector<dof_volu> &dof_volus,
    const std::vector<double> &thetas,const std::vector<double> &phis,
    nym::Array<std::complex<double>,1> &sol,
    long itheta,long iphi)
{
  nym::Vector<double,3> n_theta,n_phi,n_radius,z;
  nym::Vector<std::complex<double>,3> v,h,t;
  const double theta = thetas[itheta];
  const double phi = phis[iphi];
  unit_vectors_sph(theta,phi,n_theta,n_phi,n_radius);
  nym::Vector<std::complex<double>,3> fields, fields2;
  fields = ZZERO;
  fields2 = ZZERO;

#pragma omp parallel for schedule(dynamic,1)
  for (long i=0; i<elems.size(); ++i) {
    for (long local_face = 0; local_face < 4; ++local_face) {
      if (!faces[elems[i].faces[local_face]].abc) continue;
      long dim = max_dim_elem(rot_order, grad_order);
      std::vector<long> dofs(dim);

      for (long j=0; j<dim; ++j) dofs[j] = local_to_global_dof_tet(elems[i],dof_edges.data(),dof_faces.data(),dof_volus.data(),j,i);

      nym::Vector<double,4> splx;
      nym::Vector<nym::Vector<double,3>, 4> grad;
      std::vector<nym::Vector<double,3> > funcsh, funcse;
      double volu_trans, surf_trans;
      nym::Vector<double,3> xyz,normal;
      nym::Vector<std::complex<double>,3> efield, hfield, tp, einc, tp2;

      const long npq = 13;
      tri_rule<npq> pq;
      for (long k=0; k<npq; ++k) {
        splx = 0.0;
        for (long j=0; j<3; ++j) splx(f2v[local_face][j]) = pq.data(k,j);
        const double weight = pq.data(k,3);
        tet_trans(splx.data(),xyz,elems[i],nodes.data(),volu_trans,grad);
        calc_diff_area_face(local_face,grad,volu_trans,surf_trans);

        long oppn = 3-local_face;
        normal = -grad(oppn);
        normal /= sqrt(dot(normal,normal));
        elem_func_point(splx,dim,0,grad,funcse);

        efield = 0.0; hfield = 0.0;

        plane_wave_point_eval(alpha, k0, theta_dir, phi_dir, xyz, einc, hfield);
        hfield = (k0*ZJ*eta0) * cross(normal,hfield); // for no ground

        for (long p=0; p<dim; ++p) {
          long dof = dofs[p];
          if (dof <= -1) continue;
          efield += sol(dof)*funcse[p];
        }

        efield = cross(efield,normal);
        tp = ZJ*k0*cross(n_radius,efield);
        tp2 = tp + cross(n_radius,cross(n_radius,hfield));
        tp *= exp(ZJ*k0*dot(n_radius,xyz));
        tp2 *= exp(ZJ*k0*dot(n_radius,xyz));
#pragma omp critical
        {
          fields += weight*surf_trans*tp;
          fields2 += weight*surf_trans*tp2;
        }
      } // integration
    } // face
  } // elem

  v = n_theta*dot(fields,n_theta);
  h = n_phi*dot(fields,n_phi);
  t = v + h;
  z = abs(dot(v,conj(v))), abs(dot(h,conj(h))), abs(dot(t,conj(t)));
  for (long qq=0; qq<3; ++qq) rcs(itheta,iphi,ipol*3+qq) = 10.0*log10(z(qq)/(4.0*M_PI));


  v = n_theta*dot(fields2,n_theta);
  h = n_phi*dot(fields2,n_phi);
  t = v + h;
  z = abs(dot(v,conj(v))), abs(dot(h,conj(h))), abs(dot(t,conj(t)));
  for (long qq=0; qq<3; ++qq) rcs2(itheta,iphi,ipol*3+qq) = 10.0*log10(z(qq)/(4.0*M_PI));

}

// FEBI with or without MKL Schur, single and double
long main(long argc, char **argv)
{
  std::vector<std::string> all_args(argv,argv+argc); // read all commands
  std::string meshfile = all_args[1];
  std::cout << meshfile << std::endl;
  long num_dofs=0;
#if 1
  long global_order_rot=4;
  long global_order_grad=3;
  double freq = 17.5e9;
  //double freq = 0.3e9;
  //double freq = 8e9;
  //double freq = 1.5e9;
#else
  long global_order_rot=3;
  long global_order_grad=2;
  double freq = 10e9;
#endif
  double k0 = 2*M_PI*freq/c_zero;

  std::vector<long> ia;
  std::vector<long> ja;
  std::vector<std::complex<double> > a;
  std::vector<std::set<long> > spt;

  std::vector<node> nodes;
  std::vector<element> elms;
  std::vector<face> faces;
  std::vector<edge> edges;
  std::vector<face_be> faces_be;
  std::vector<edge_be> edges_be;
  std::vector<node_be> nodes_be;
  std::vector<dof_edge> dof_edges;
  std::vector<dof_face> dof_faces;
  std::vector<dof_volu> dof_volus;

  main_pre(meshfile,nodes,elms,faces,edges,faces_be,edges_be,nodes_be);
  assign_dofs(elms,faces,edges,dof_edges,dof_faces,dof_volus,num_dofs,global_order_rot,global_order_grad);

  long num_elems = elms.size();
  long num_faces = faces.size();
  long num_faces_be = faces_be.size();

  std::cout << num_elems << '\t' << num_faces_be << std::endl;

  spt.resize(num_dofs);

  // sparse pattern
  const long dim_elem = max_dim_elem(global_order_rot, global_order_grad);
  const long dim_face = max_dim_face(global_order_rot, global_order_grad);
  std::vector<long> dofs(dim_elem),row_dofs(dim_face),col_dofs(dim_face);
  for (long i=0; i<elms.size(); ++i) {
    for (long j=0; j<dim_elem; ++j) dofs[j] = local_to_global_dof_tet(elms[i],dof_edges.data(),dof_faces.data(),dof_volus.data(),j,i);
    fill___(dim_elem, dofs.data(), dofs.data(),spt);
  }

  //////////////////////////////////////////////////////////////////////////////////////////////
  // bi dof <-> global dofs
  // bidofs: global bi dofs
  // indofs: global interior dofs
  // gd2bd: global dof to bi dof
  // gd2id: global dof to interior dof
  std::vector<long> bidofs,indofs,gd2bd(num_dofs,-1),gd2id(num_dofs,-1);
  std::set<long> xdofs;

  for(long i=0; i<num_faces_be; ++i) {
    bi_get_face_dofs(i,dim_face,row_dofs.data(),faces_be.data(),elms.data(),dof_edges.data(),dof_faces.data(),dof_volus.data());
    for (long j=0; j<dim_face; ++j) if (row_dofs[j]>-1) xdofs.insert(row_dofs[j]); // remvoe -1
  }

  bidofs.assign(xdofs.begin(),xdofs.end());
  for(long i=0; i<bidofs.size(); ++i) gd2bd[bidofs[i]] = i;
  std::cout << "bi dofs size: " << bidofs.size() << std::endl;
  for (long i=0; i<num_dofs; ++i) {
    if (gd2bd[i]==-1) indofs.push_back(i);
  }
  for(long i=0; i<indofs.size(); ++i) gd2id[indofs[i]] = i;
  std::cout << "interior dofs size: " << indofs.size() << std::endl;
  std::cout << "bi + interior dofs size: " << bidofs.size() + indofs.size() << std::endl;

#ifdef __BI_BC__
  for(long i=0; i<num_faces_be; ++i) {
    bi_get_face_dofs(i,dim_face,row_dofs.data(),faces_be.data(),elms.data(),dof_edges.data(),dof_faces.data(),dof_volus.data());
    for (long j=0; j<num_faces_be; ++j) {
      bi_get_face_dofs(j,dim_face,col_dofs.data(),faces_be.data(),elms.data(),dof_edges.data(),dof_faces.data(),dof_volus.data());
      fill___(dim_face, row_dofs.data(), col_dofs.data(),spt);
    }
  }
#endif
  printf("done for fill sparse pattern.\n");

  // show
  show___(spt,ia,ja,a);
  printf("done for show sparse pattern.\n");
  ////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // system matrix
  double t1, t2;
  t1 = omp_get_wtime();
#pragma omp parallel for schedule(dynamic,1)
  for (long i=0; i<elms.size(); ++i) {
    long dim = dim_elem;
    std::vector<long> dofs(dim_elem);
    for (long j=0; j<dim; ++j) dofs[j] = local_to_global_dof_tet(elms[i],dof_edges.data(),dof_faces.data(),dof_volus.data(),j,i);
    nym::Array<double,2> s_mat(dim,dim), t_mat(dim,dim);
    volu_mat_curl(dim,elms[i],nodes.data(),edges.data(),1,s_mat.data());
    volu_mat_curl(dim,elms[i],nodes.data(),edges.data(),0,t_mat.data());
    nym::Array<std::complex<double>,2> mat(dim,dim);
    std::complex<double> mu_r(1,0), eps_r(1,0);
    mat = s_mat/mu_r - k0*k0*eps_r*t_mat;
    push_data_(&dim, dofs.data(), dofs.data(), mat.data(),ia,ja,a);
  }
  printf("time for volu fill : %f s\n", omp_get_wtime()-t1);

#ifdef __BI_BC__
  // L op
#pragma omp parallel for schedule(dynamic,1)
  for (long iface=0; iface<num_faces_be; ++iface) {
    std::vector<long> row_dofs(dim_face),col_dofs(dim_face);
    long dim = dim_face;
    bi_get_face_dofs(iface,dim,row_dofs.data(),faces_be.data(),elms.data(),dof_edges.data(),dof_faces.data(),dof_volus.data());
    const long npq = 13;
    nym::Array<double,2> obs_pq(npq,3), sim_pq(npq,3);
    nym::Array<nym::Vector<std::complex<double>,3>,2> vfs(npq,dim);
    nym::Array<std::complex<double>,2> vfs2(npq,dim);

    test_div(iface,dim,obs_pq,sim_pq,vfs,vfs2,faces_be.data(),elms.data(),nodes.data());

    for (long jface=0; jface<num_faces_be; ++jface) {
      bi_get_face_dofs(jface,dim,col_dofs.data(),faces_be.data(),elms.data(),dof_edges.data(),dof_faces.data(),dof_volus.data());
      nym::Array<std::complex<double>,2> mat(dim,dim);
      mat = ZZERO;

      long jelem = faces_be[jface].elem_num_fe;
      long jlocal_face = faces_be[jface].elem_face_fe;
      bool near_interaction = false;
      if (iface == jface) near_interaction = true;

      nym::Array<double,2> src_pq(npq,3), pts(npq,3);
      nym::Array<nym::Vector<std::complex<double>,3>,2> vfsx(npq,dim);
      nym::Array<std::complex<double>,2> vfs2x(npq,dim);

      if (near_interaction == false) {
        test_div(jface,dim,src_pq,pts,vfsx,vfs2x,faces_be.data(),elms.data(),nodes.data());
      }

      for(long iquad = 0; iquad<npq; ++iquad) {
        nym::Vector<double,3> obs;
        for (long i=0; i<3; ++i) obs(i) = obs_pq(iquad,i);
        nym::Array<nym::Vector<std::complex<double>,3>,1> vfsy(dim);
        nym::Array<std::complex<double>,1> vfs2y(dim);
        vfsy = ZZERO;
        vfs2y = ZZERO;
        if (near_interaction) {
          nym::Vector<double,3> spq;
          for (long i=0; i<3; ++i) spq(i) = sim_pq(iquad,i);
          sing_duffy(jelem,jlocal_face,dim,k0,obs,spq,vfsy,vfs2y,faces_be.data(),elms.data(),nodes.data());
        } else {
          for (long iquad2 = 0; iquad2<npq; ++iquad2) {
            nym::Vector<double,3> src;
            for (long i=0; i<3; ++i) src(i) = src_pq(iquad2,i);
            std::complex<double> g0 = gnfn(k0,obs,src);
            for (long i=0; i<dim; ++i) {
              vfsy(i) += g0*vfsx(iquad2,i);
              vfs2y(i) += g0*vfs2x(iquad2,i);
            }
          }
        }

        for (long i=0; i<dim; ++i) {
          for (long j=0; j<dim; ++j) {
            mat(i,j) += (ZJ*k0)*dot(vfs(iquad,i),vfsy(j)) - (ZJ/k0)*vfs2(iquad,i)*vfs2y(j);
          }
        }
      }

      mat *= (2.0*ZJ*k0);
      push_data_(&dim, row_dofs.data(), col_dofs.data(), mat.data(),ia,ja,a);
    }
  }
#endif

  std::cout << "done with filling system matrix" << std::endl;

#ifdef __SCHUR__

  ////////////////////////////////////////////////////////////////////////////////////////////////////////////
#ifdef SINGLE_PRECISION
  nym::Array<std::complex<float>,2> kbb;
#else
  nym::Array<std::complex<double>,2> kbb;
#endif

  kbb.resize(bidofs.size(),bidofs.size());
#ifdef SINGLE_PRECISION
  kbb = std::complex<float>(0,0);
#else
  kbb = ZZERO;
#endif

  // do Schur Complement using PARDISO
  std::cout << "Start Schur Complement using PARDISO" << std::endl;
  std::vector<long> perm(num_dofs,0);
  for (long i=0; i<num_dofs; ++i) {
    if (gd2bd[i]>-1) perm[i] = 1;
  }
  schur(6,ia.size()-1,a.data(),ia.data(),ja.data(),kbb.data(),perm.data());
  std::cout << "Done with Schur Complement using PARDISO" << std::endl;

  // mkl fact full matrix
  nym::Array<long,1> ipiv(kbb.extent(0));
#ifdef SINGLE_PRECISION
  LAPACKE_cgetrf(LAPACK_ROW_MAJOR,kbb.extent(0),kbb.extent(1),(MKL_Complex8*)kbb.data(),kbb.extent(0),ipiv.data());
#else
  LAPACKE_zgetrf(LAPACK_ROW_MAJOR,kbb.extent(0),kbb.extent(1),(MKL_Complex16*)kbb.data(),kbb.extent(0),ipiv.data());
#endif

  std::vector<std::complex<double> >().swap(a);
  std::vector<long>().swap(ia);
  std::vector<long>().swap(ja);
  ////////////////////////////////////////////////////////////////////////////////////////////////////////////
#else

  pardiso_solver cs;
#ifdef __SYMM_UP_TRI__
  cs.init(6,ia.size()-1,a.data(),ia.data(),ja.data());
#else
  cs.init(13,ia.size()-1,a.data(),ia.data(),ja.data());
#endif
  std::cout << "done with factorization..." << std::endl;

  std::cout << "get condition number..." << std::endl;
  condest(ia,ja,a,cs);

#endif // __SCHUR__

  //const long ntheta = 241;
  //const long ntheta = 61; // blades
  const long ntheta = 121; // cube
  //const long ntheta = 361; // blades
  std::vector<double> thetas(ntheta), phis(1);
  for (long i=0; i<ntheta; ++i) thetas[i] = -M_PI/3.0+static_cast<double>(i)*M_PI/(180.0);
  //for (long i=0; i<ntheta; ++i) thetas[i] = static_cast<double>(i)*M_PI/(360.0); // duct
  //for (long i=0; i<ntheta; ++i) thetas[i] = static_cast<double>(i)*M_PI/(360.0); // cube
  //for (long i=0; i<ntheta; ++i) thetas[i] = static_cast<double>(i)*M_PI/(180.0)+M_PI/6.0; // blades
  phis[0] = static_cast<double>(90)*M_PI/180.0;
  //phis[0] = static_cast<double>(0)*M_PI/180.0; // blades, duct
  nym::Array<std::complex<double>,1> rhs(num_dofs), sln(num_dofs);
  nym::Array<double,3> rcs(thetas.size(), phis.size(),6);
  nym::Array<double,3> rcs2(thetas.size(), phis.size(),6);

  std::cout << "come to RCS calculation..." << std::endl;
  std::ofstream ofs("rcs_out.out");
  for (long itheta=0; itheta<ntheta; ++itheta) {
    const double theta_inc = thetas[itheta];
    const double phi_inc = phis[0];
    for (long ipol = 0; ipol<2; ++ipol) {
      double alpha = 0.5*M_PI*ipol;
      rhs = ZZERO;
      sln = ZZERO;
      gen_rhs(alpha,k0,theta_inc,phi_inc,global_order_rot,global_order_grad,elms,faces,edges,nodes,dof_edges,dof_faces,dof_volus,rhs);
#ifdef __SCHUR__
#ifdef SINGLE_PRECISION
      nym::Array<std::complex<float>,1> ppp(kbb.extent(0));
      ppp = std::complex<float>(0,0);
#else
      nym::Array<std::complex<double>,1> ppp(kbb.extent(0));
      ppp = ZZERO;
#endif
      for (long ip =0; ip<kbb.extent(0); ++ip ) ppp(ip) = rhs(bidofs[ip]);
#ifdef SINGLE_PRECISION
      LAPACKE_cgetrs(LAPACK_ROW_MAJOR,'N',kbb.extent(0),1,(MKL_Complex8*)kbb.data(),kbb.extent(0),ipiv.data(),(MKL_Complex8*)ppp.data(),1);
#else
      LAPACKE_zgetrs(LAPACK_ROW_MAJOR,'N',kbb.extent(0),1,(MKL_Complex16*)kbb.data(),kbb.extent(0),ipiv.data(),(MKL_Complex16*)ppp.data(),1);
#endif
      for (long ip =0; ip<kbb.extent(0); ++ip ) sln(bidofs[ip]) = ppp(ip);
#else
      cs.solve(rhs.data(),sln.data(),1);
#endif
      calc_rcs_abc_no_2(alpha,theta_inc,phi_inc,ipol,rcs,rcs2,k0,global_order_rot,global_order_grad,elms,faces,nodes,dof_edges,dof_faces,dof_volus,thetas,phis,sln,itheta,0);
    }
    ofs << std::fixed << std::setw(20) << theta_inc / M_PI*180.0 << std::setw(20) << rcs(itheta,0,1) << std::setw(20) << rcs(itheta,0,3)
      << std::setw(20) << rcs2(itheta,0,1) << std::setw(20) << rcs2(itheta,0,3) << std::endl;
    std::cout << std::fixed << std::setw(20) << theta_inc / M_PI*180.0 << std::setw(20) << rcs(itheta,0,1) << std::setw(20) << rcs(itheta,0,3)
      << std::setw(20) << rcs2(itheta,0,1) << std::setw(20) << rcs2(itheta,0,3) << std::endl;
  }
  ofs.close();

  return 0;
}

