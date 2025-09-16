#ifndef __DOF__
#define __DOF__
#include "env_vars.h"
#include "mesh.h"

struct dof_node {
  //long free;
  bool  dof;
  long  dofIdx;
  long  lyotDofIdx;
  long  vertices[2]; // use to store two ending nodes for a midnode
};

struct dof_edge {
  //long free;
  long tree;
  long w;
  long g[max_edge_grad_dim];
  long v[max_edge_grad_dim];
  long rho[max_edge_grad_dim];
  long chi[max_edge_grad_dim];
  long assigned;
  long assigned_g;
  long assigned_rho;
  long assigned_chi;
};

struct dof_face {
  //long free;
  long r[max_face_rot_dim];
  long g[max_face_grad_dim];
  long v[max_face_grad_dim];
  long rho[max_face_grad_dim];
  long chi[max_face_grad_dim];
  long assigned;
  long assigned_g;
  long assigned_rho;
  long assigned_chi;
};

struct dof_volu {
  //long free;
  long r[max_volu_rot_dim];
  long g[max_volu_grad_dim];
  long v[max_volu_grad_dim];
  long rho[max_volu_grad_dim];
  long chi[max_volu_grad_dim];
  long assigned;
  long assigned_g;
  long assigned_rho;
  long assigned_chi;
};

void dof_assign_volu(long order_rot, long order_grad, long &dof_total, long *r, long *g);
void dof_assign_face(long order_rot, long order_grad, long &dof_total, long *r, long *g);
void dof_assign_edge(long order_rot, long order_grad, long &dof_total, long &w, long *g);
void dof_assign_edge(long tree, long order_rot, long order_grad, long &dof_total, long &w, long *g);

void dof_assign_volu(bool rg, long order_rot, long order_grad, long &dof_total, long *r, long *g);
void dof_assign_face(bool rg, long order_rot, long order_grad, long &dof_total, long *r, long *g);
void dof_assign_edge(bool rg, long order_rot, long order_grad, long &dof_total, long &w, long *g);
void dof_assign_edge(bool rg, long tree, long order_rot, long order_grad, long &dof_total, long &w, long *g);

long local_to_global_dof_node(face &tri, dof_node *dof_nodes, const long local);
long local_tri_to_local_tet_index(long local_face,long local);
long local_tri_to_local_tet_index(long opt, long local_face,long local);

long local_to_global_dof_tet(element &elem, dof_edge *dof_edges, dof_face *dof_faces, dof_volu *dof_volus,
                            const long local, const long elem_id);

long local_to_global_dof_tet(long opt, element &elem,
                            dof_node *dof_nodes, dof_edge *dof_edges,
                            dof_face *dof_faces, dof_volu *dof_volus,
                            const long local, const long elem_id);


long max_dim_elem(const long order_rot, const long order_grad);
long max_dim_face(long order_rot, long order_grad);
long max_dim_elem(bool rg, const long order_rot, const long order_grad);
long max_dim_face(bool rg, long order_rot, long order_grad);

void bi_get_face_dofs(long be_face_num,long dim, long *dofs,face_be *faces_be,element *elems,dof_edge *dof_edges,dof_face *dof_faces, dof_volu *dof_volus);
void assign_dofs(std::vector<element> &elms,std::vector<face> &faces, std::vector<edge> &edges,std::vector<dof_edge> &dof_edges, std::vector<dof_face> &dof_faces, std::vector<dof_volu> &dof_volus, long &num_dofs,long global_order_rot, long global_order_grad);

#endif
