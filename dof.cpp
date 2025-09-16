#include "dof.h"
#include <stdio.h>
#include <cstdlib>

void dof_assign_volu(long order_rot, long order_grad, long &dof_total, long *r, long *g)
{
  for(long i=0; i<max_volu_rot_dim;++i) r[i] = -1;
  for(long i=0; i<max_volu_grad_dim;++i) g[i] = -1;
  if (order_rot>2) {
    r[0]      = dof_total++;
    r[1]      = dof_total++;
    r[2]      = dof_total++;
  }
  if (order_rot>3) {
    r[3]      = dof_total++;
    r[4]      = dof_total++;
    r[5]      = dof_total++;
    r[6]      = dof_total++;
    r[7]      = dof_total++;
    r[8]      = dof_total++;
    r[9]      = dof_total++;
    r[10]     = dof_total++;
  }
  if (order_rot>4) {
    printf("IE: invalid volu rot-order in DOF_ASSIGN_VOLU\n");
    exit(1);
  }

  if (order_grad>2) {
    g[0]      = dof_total++;
  }
  if (order_grad>3) {
    g[1]      = dof_total++;
    g[2]      = dof_total++;
    g[3]      = dof_total++;
  }
  if (order_grad>4) {
    printf("IE: invalid face grad-order in DOF_ASSIGN_VOLU\n");
    exit(1);
  }
}

void dof_assign_face(long order_rot,long order_grad,long &dof_total,long *r,long *g)
{
  for(long i=0; i<max_face_rot_dim;++i) r[i] = -1;
  for(long i=0; i<max_face_grad_dim;++i) g[i] = -1;

  if (order_rot>1) {
    r[0]      = dof_total++;
    r[1]      = dof_total++;
  }
  if (order_rot>2) {
    r[2]      = dof_total++;
    r[3]      = dof_total++;
    r[4]      = dof_total++;
  }
  if (order_rot>3) {
    r[5]      = dof_total++;
    r[6]      = dof_total++;
    r[7]      = dof_total++;
    r[8]      = dof_total++;
  }
  if (order_rot>4) {
    printf("IE: invalid face rot-order in DOF_ASSIGN_FACE\n");
    exit(1);
  }

  // Assign <g>:
  if (order_grad>1) {
    g[0]      = dof_total++;
  }
  if (order_grad>2) {
    g[1]      = dof_total++;
    g[2]      = dof_total++;
  }
  if (order_grad>3) {
    g[3]      = dof_total++;
    g[4]      = dof_total++;
    g[5]      = dof_total++;
  }
  if (order_grad>4) {
    printf("IE: invalid face grad-order in DOF_ASSIGN_FACE\n");
    exit(1);
  }
}

void dof_assign_edge(long order_rot,long order_grad,long &dof_total,long &w,long *g)
{
  w = -1;
  for (long i=0; i<max_edge_grad_dim; ++i) g[i] = -1;

  if (order_rot>0) w = dof_total++;

  if (order_grad>0) g[0] = dof_total++;
  if (order_grad>1) g[1] = dof_total++;
  if (order_grad>2) g[2] = dof_total++;
  if (order_grad>3) g[3] = dof_total++;
  if (order_grad>4) {
    printf("invalid edge grad-order in DOF_ASSIGN_EDGE\n"); exit(1);
  }
}

// this is changed
void dof_assign_edge(long tree,long order_rot,long order_grad,long &dof_total,long &w,long *g)
{
  w = -1;
  for (long i=0; i<max_edge_grad_dim; ++i) g[i] = -1;

  if (order_rot>0 && tree==0) w = dof_total++; // must ensure it is not on a tree

  if (order_grad>0) g[0] = dof_total++;
  if (order_grad>1) g[1] = dof_total++;
  if (order_grad>2) g[2] = dof_total++;
  if (order_grad>3) g[3] = dof_total++;
  if (order_grad>4) {
    printf("invalid edge grad-order in dof_assign_edge\n");
    exit(1);
  }
}

// ====================================================
// ====================================================

void dof_assign_volu(bool rg, long order_rot, long order_grad, long &dof_total, long *r, long *g)
{
  if (rg) // true: rot
  {
    for(long i=0; i<max_volu_rot_dim;++i) r[i] = -1;
    if (order_rot>2) {
      r[0]      = dof_total++;
      r[1]      = dof_total++;
      r[2]      = dof_total++;
    }
    if (order_rot>3) {
      r[3]      = dof_total++;
      r[4]      = dof_total++;
      r[5]      = dof_total++;
      r[6]      = dof_total++;
      r[7]      = dof_total++;
      r[8]      = dof_total++;
      r[9]      = dof_total++;
      r[10]     = dof_total++;
    }
    if (order_rot>4) {
      printf("IE: invalid volu rot-order in DOF_ASSIGN_VOLU\n");
      exit(1);
    }
  }
  else
  {
    for(long i=0; i<max_volu_grad_dim;++i) g[i] = -1;

    if (order_grad>2) {
      g[0]      = dof_total++;
    }
    if (order_grad>3) {
      g[1]      = dof_total++;
      g[2]      = dof_total++;
      g[3]      = dof_total++;
    }
    if (order_grad>4) {
      printf("IE: invalid face grad-order in DOF_ASSIGN_VOLU\n");
      exit(1);
    }
  }
}

void dof_assign_face(bool rg, long order_rot,long order_grad,long &dof_total,long *r,long *g)
{
  if (rg) // true: rot
  {
    for(long i=0; i<max_face_rot_dim;++i) r[i] = -1;
    if (order_rot>1) {
      r[0]      = dof_total++;
      r[1]      = dof_total++;
    }
    if (order_rot>2) {
      r[2]      = dof_total++;
      r[3]      = dof_total++;
      r[4]      = dof_total++;
    }
    if (order_rot>3) {
      r[5]      = dof_total++;
      r[6]      = dof_total++;
      r[7]      = dof_total++;
      r[8]      = dof_total++;
    }
    if (order_rot>4) {
      printf("IE: invalid face rot-order in DOF_ASSIGN_FACE\n");
      exit(1);
    }
  }
  else
  {
    for(long i=0; i<max_face_grad_dim;++i) g[i] = -1;
    // Assign <g>:
    if (order_grad>1) {
      g[0]      = dof_total++;
    }
    if (order_grad>2) {
      g[1]      = dof_total++;
      g[2]      = dof_total++;
    }
    if (order_grad>3) {
      g[3]      = dof_total++;
      g[4]      = dof_total++;
      g[5]      = dof_total++;
    }
    if (order_grad>4) {
      printf("IE: invalid face grad-order in DOF_ASSIGN_FACE\n");
      exit(1);
    }
  }
}

void dof_assign_edge(bool rg, long order_rot,long order_grad,long &dof_total,long &w,long *g)
{
  if (rg) // true: rot
  {
    w = -1;
    if (order_rot>0) w = dof_total++;
  }
  else
  {
    for (long i=0; i<max_edge_grad_dim; ++i) g[i] = -1;
    if (order_grad>0) g[0] = dof_total++;
    if (order_grad>1) g[1] = dof_total++;
    if (order_grad>2) g[2] = dof_total++;
    if (order_grad>3) g[3] = dof_total++;
    if (order_grad>4) {
      printf("invalid edge grad-order in DOF_ASSIGN_EDGE\n"); exit(1);
    }
  }
}

// this is changed
void dof_assign_edge(bool rg, long tree,long order_rot,long order_grad,long &dof_total,long &w,long *g)
{
  if (rg) // true: rot
  {
    w = -1;
    if (order_rot>0 && tree==0) w = dof_total++; // must ensure it is not on a tree
  }
  else
  {
    for (long i=0; i<max_edge_grad_dim; ++i) g[i] = -1;
    if (order_grad>0) g[0] = dof_total++;
    if (order_grad>1) g[1] = dof_total++;
    if (order_grad>2) g[2] = dof_total++;
    if (order_grad>3) g[3] = dof_total++;
    if (order_grad>4) {
      printf("invalid edge grad-order in dof_assign_edge\n");
      exit(1);
    }
  }
}

// ====================================================
// ====================================================

long local_to_global_dof_node(face &tri, dof_node *dof_nodes, const long local)
{
  long tempnode;
  switch(local) {
    case 0 ... 2:
      tempnode = tri.vertices[local];
      if (!dof_nodes[tempnode].dof) {printf("invalid dof_node in local_to_global_dof_node\n"); exit(1);}
      if (dof_nodes[tempnode].dofIdx<0) {printf("dof_nodes[%i].dofIdx = %i\n",tempnode,dof_nodes[tempnode].dofIdx); exit(1);}
      return dof_nodes[tempnode].dofIdx;
    default:
      printf("invalid local dof in local_to_global_dof_node\n"); exit(1);
  }
  return -1;
}

long local_tri_to_local_tet_index(long local_face,long local)
{
  long faceedges[3];
  for (long i=0; i<3; ++i) faceedges[i] = f2e[local_face][i];

  switch( local ) {
    case 0 ... 2:
      return faceedges[local];
    case 3 ... 5:
      return 6 + faceedges[local-3];
    case 6 ... 7:
      return 12 + 4*(local-6) + local_face;
    case 8 ... 10:
      return 20 + faceedges[local-8];
    case 11:
      return 26 + local_face;
    case 12 ... 14:
      return 30 + 4*(local-12) + local_face;
    case 15 ... 17:
      return 45 + faceedges[local-15];
    case 18 ... 19:
      return 51 + 4*(local-18) + local_face;
    case 20 ... 23:
      return 60 + 4*(local-20) + local_face;
    case 24 ... 26:
      return 84 + faceedges[local-24];
    case 27 ... 29:
      return 90 + 4*(local-27) + local_face;
    default:
      printf( "error: local tri to local tet\n"); exit(1);
  }
  return -1;
}

long local_tri_to_local_tet_index(long opt, long local_face,long local)
{
  long faceedges[3];
  for (long i=0; i<3; ++i) faceedges[i] = f2e[local_face][i];

  if (opt == 0)  // rot
  {
    switch( local ) {
      case 0 ... 2:
        return faceedges[local];//w
      case 3 ... 4:
        return 6 + 4*(local-3) + local_face;//r
      case 5 ... 7:
        return 14 + 4*(local-5) + local_face;//r
      case 8 ... 11:
        return 29 + 4*(local-8) + local_face;//r
      default:
        printf( "error: local tri to local tet\n"); exit(1);
    }
    return -1;
  }
  else //if (opt == 1 || opt == 2) // grad, rho
  {
    switch( local ) {
      case 0 ... 2:
        return f2v[local_face][local];
      case 3 ... 5:
        return 4 + faceedges[local-3];//g
      case 6 ... 8:
        return 10 + faceedges[local-6];//g
      case 9:
        return 16 + local_face;//g
      case 10 ... 12:
        return 20 + faceedges[local-10];//g
      case 13 ... 14:
        return 26 + 4*(local-13) + local_face;//g
      case 15 ... 17:
        return 35 + faceedges[local-15];//g
      case 18 ... 20:
        return 41 + 4*(local-18) + local_face;//g
      default:
        printf( "error: local tri to local tet\n"); exit(1);
    }
    return -1;
  }
  //else return -1;
}


long local_to_global_dof_tet(element &elem, dof_edge *dof_edges, dof_face *dof_faces, dof_volu *dof_volus,
                            const long local, const long elem_id)
{
  long tempedge,tempface;
  switch(local) {
    case 0 ... 5:
      tempedge = elem.edges[local];
      return dof_edges[tempedge].w;
    case 6 ... 11:
      tempedge = elem.edges[local-6];
      return dof_edges[tempedge].g[0];
    case 12 ... 15:
      tempface = elem.faces[local-12];
      return dof_faces[tempface].r[0];
    case 16 ... 19:
      tempface = elem.faces[local-16];
      return dof_faces[tempface].r[1];
    case 20 ... 25:
      tempedge = elem.edges[local-20];
      return dof_edges[tempedge].g[1];
    case 26 ... 29:
      tempface = elem.faces[local-26];
      return dof_faces[tempface].g[0];
    case 30 ... 33:
      tempface = elem.faces[local-30];
      return dof_faces[tempface].r[2];
    case 34 ... 37:
      tempface = elem.faces[local-34];
      return dof_faces[tempface].r[3];
    case 38 ... 41:
      tempface = elem.faces[local-38];
      return dof_faces[tempface].r[4];
    case 42 ... 44:
      return dof_volus[elem_id].r[local-42];
    case 45 ... 50:
      tempedge = elem.edges[local-45];
      return dof_edges[tempedge].g[2];
    case 51 ... 54:
      tempface = elem.faces[local-51];
      return dof_faces[tempface].g[1];
    case 55 ... 58:
      tempface = elem.faces[local-55];
      return dof_faces[tempface].g[2];
    case 59:
      return dof_volus[elem_id].g[local-59];
    case 60 ... 63:
      tempface = elem.faces[local-60];
      return dof_faces[tempface].r[5];
    case 64 ... 67:
      tempface = elem.faces[local-64];
      return dof_faces[tempface].r[6];
    case 68 ... 71:
      tempface = elem.faces[local-68];
      return dof_faces[tempface].r[7];
    case 72 ... 75:
      tempface = elem.faces[local-72];
      return dof_faces[tempface].r[8];
    case 76 ... 83:
      return dof_volus[elem_id].r[local-76+3];
    case 84 ... 89:
      tempedge = elem.edges[local-84];
      return dof_edges[tempedge].g[3];
    case 90 ... 93:
      tempface = elem.faces[local-90];
      return dof_faces[tempface].g[3];
    case 94 ... 97:
      tempface = elem.faces[local-94];
      return dof_faces[tempface].g[4];
    case 98 ... 101:
      tempface = elem.faces[local-98];
      return dof_faces[tempface].g[5];
    case 102 ... 104:
      return dof_volus[elem_id].g[local-102+1];
    default:
      printf("invalid local dof in LOCAL_TO_GLOBAL_DOF_TET\n"); exit(1);
  }
  return -1;
}

/*
long local_to_global_dof_tet(long opt, element &elem,
                            dof_node *dof_nodes, dof_edge *dof_edges,
                            dof_face *dof_faces, dof_volu *dof_volus,
                            const long local, const long elem_id)
{
  if (opt == 0)  // rot
  {
    long tempedge,tempface;
    switch(local) {
      case 0 ... 5:
        tempedge = elem.edges[local];
        return dof_edges[tempedge].w;
      case 6 ... 9:
        tempface = elem.faces[local-6];
        return dof_faces[tempface].r[0];
      case 10 ... 13:
        tempface = elem.faces[local-10];
        return dof_faces[tempface].r[1];
      case 14 ... 17:
        tempface = elem.faces[local-14];
        return dof_faces[tempface].r[2];
      case 18 ... 21:
        tempface = elem.faces[local-18];
        return dof_faces[tempface].r[3];
      case 22 ... 25:
        tempface = elem.faces[local-22];
        return dof_faces[tempface].r[4];
      case 26 ... 28:
        return dof_volus[elem_id].r[local-26];
      case 29 ... 32:
        tempface = elem.faces[local-29];
        return dof_faces[tempface].r[5];
      case 33 ... 36:
        tempface = elem.faces[local-33];
        return dof_faces[tempface].r[6];
      case 37 ... 40:
        tempface = elem.faces[local-37];
        return dof_faces[tempface].r[7];
      case 41 ... 44:
        tempface = elem.faces[local-41];
        return dof_faces[tempface].r[8];
      case 45 ... 52:
        return dof_volus[elem_id].r[local-45+3];
      default:
        printf("invalid local dof in LOCAL_TO_GLOBAL_DOF_TET\n"); exit(1);
    }
    return -1;
  }
  else if (opt == 1) // grad
  {
    long tempnode, tempedge,tempface;
    switch(local) {
      case 0 ... 3:
        tempnode = elem.vertices[local];
        return dof_nodes[tempnode].g;
      case 4 ... 9:
        tempedge = elem.edges[local-4];
        return dof_edges[tempedge].g[0];
      case 10 ... 15:
        tempedge = elem.edges[local-10];
        return dof_edges[tempedge].g[1];
      case 16 ... 19:
        tempface = elem.faces[local-16];
        return dof_faces[tempface].g[0];
      case 20 ... 25:
        tempedge = elem.edges[local-20];
        return dof_edges[tempedge].g[2];
      case 26 ... 29:
        tempface = elem.faces[local-26];
        return dof_faces[tempface].g[1];
      case 30 ... 33:
        tempface = elem.faces[local-30];
        return dof_faces[tempface].g[2];
      case 34:
        return dof_volus[elem_id].g[local-34];
      case 35 ... 40:
        tempedge = elem.edges[local-35];
        return dof_edges[tempedge].g[3];
      case 41 ... 44:
        tempface = elem.faces[local-41];
        return dof_faces[tempface].g[3];
      case 45 ... 48:
        tempface = elem.faces[local-45];
        return dof_faces[tempface].g[4];
      case 49 ... 52:
        tempface = elem.faces[local-49];
        return dof_faces[tempface].g[5];
      case 53 ... 55:
        return dof_volus[elem_id].g[local-53+1];
      default:
        printf("invalid local dof in LOCAL_TO_GLOBAL_DOF_TET\n"); exit(1);
    }
    return -1;
  }
  else if (opt == 2) // rho
  {
    long tempnode, tempedge,tempface;
    switch(local) {
      case 0 ... 3:
        tempnode = elem.vertices[local];
        return dof_nodes[tempnode].rho;
      case 4 ... 9:
        tempedge = elem.edges[local-4];
        return dof_edges[tempedge].rho[0];
      case 10 ... 15:
        tempedge = elem.edges[local-10];
        return dof_edges[tempedge].rho[1];
      case 16 ... 19:
        tempface = elem.faces[local-16];
        return dof_faces[tempface].rho[0];
      case 20 ... 25:
        tempedge = elem.edges[local-20];
        return dof_edges[tempedge].rho[2];
      case 26 ... 29:
        tempface = elem.faces[local-26];
        return dof_faces[tempface].rho[1];
      case 30 ... 33:
        tempface = elem.faces[local-30];
        return dof_faces[tempface].rho[2];
      case 34:
        return dof_volus[elem_id].rho[local-34];
      case 35 ... 40:
        tempedge = elem.edges[local-35];
        return dof_edges[tempedge].rho[3];
      case 41 ... 44:
        tempface = elem.faces[local-41];
        return dof_faces[tempface].rho[3];
      case 45 ... 48:
        tempface = elem.faces[local-45];
        return dof_faces[tempface].rho[4];
      case 49 ... 52:
        tempface = elem.faces[local-49];
        return dof_faces[tempface].rho[5];
      case 53 ... 55:
        return dof_volus[elem_id].rho[local-53+1];
      default:
        printf("invalid local dof in LOCAL_TO_GLOBAL_DOF_TET\n"); exit(1);
    }
    return -1;
  }
  else if (opt == 3) // v
  {
    long tempnode, tempedge,tempface;
    switch(local) {
      case 0 ... 3:
        tempnode = elem.vertices[local];
        return dof_nodes[tempnode].v;
      case 4 ... 9:
        tempedge = elem.edges[local-4];
        return dof_edges[tempedge].v[0];
      case 10 ... 15:
        tempedge = elem.edges[local-10];
        return dof_edges[tempedge].v[1];
      case 16 ... 19:
        tempface = elem.faces[local-16];
        return dof_faces[tempface].v[0];
      case 20 ... 25:
        tempedge = elem.edges[local-20];
        return dof_edges[tempedge].v[2];
      case 26 ... 29:
        tempface = elem.faces[local-26];
        return dof_faces[tempface].v[1];
      case 30 ... 33:
        tempface = elem.faces[local-30];
        return dof_faces[tempface].v[2];
      case 34:
        return dof_volus[elem_id].v[local-34];
      case 35 ... 40:
        tempedge = elem.edges[local-35];
        return dof_edges[tempedge].v[3];
      case 41 ... 44:
        tempface = elem.faces[local-41];
        return dof_faces[tempface].v[3];
      case 45 ... 48:
        tempface = elem.faces[local-45];
        return dof_faces[tempface].v[4];
      case 49 ... 52:
        tempface = elem.faces[local-49];
        return dof_faces[tempface].v[5];
      case 53 ... 55:
        return dof_volus[elem_id].v[local-53+1];
      default:
        printf("invalid local dof in LOCAL_TO_GLOBAL_DOF_TET\n"); exit(1);
    }
    return -1;
  }
  else if (opt == 4) // chi
  {
    long tempnode, tempedge,tempface;
    switch(local) {
      case 0 ... 3:
        tempnode = elem.vertices[local];
        return dof_nodes[tempnode].chi;
      case 4 ... 9:
        tempedge = elem.edges[local-4];
        return dof_edges[tempedge].chi[0];
      case 10 ... 15:
        tempedge = elem.edges[local-10];
        return dof_edges[tempedge].chi[1];
      case 16 ... 19:
        tempface = elem.faces[local-16];
        return dof_faces[tempface].chi[0];
      case 20 ... 25:
        tempedge = elem.edges[local-20];
        return dof_edges[tempedge].chi[2];
      case 26 ... 29:
        tempface = elem.faces[local-26];
        return dof_faces[tempface].chi[1];
      case 30 ... 33:
        tempface = elem.faces[local-30];
        return dof_faces[tempface].chi[2];
      case 34:
        return dof_volus[elem_id].chi[local-34];
      case 35 ... 40:
        tempedge = elem.edges[local-35];
        return dof_edges[tempedge].chi[3];
      case 41 ... 44:
        tempface = elem.faces[local-41];
        return dof_faces[tempface].chi[3];
      case 45 ... 48:
        tempface = elem.faces[local-45];
        return dof_faces[tempface].chi[4];
      case 49 ... 52:
        tempface = elem.faces[local-49];
        return dof_faces[tempface].chi[5];
      case 53 ... 55:
        return dof_volus[elem_id].chi[local-53+1];
      default:
        printf("invalid local dof in LOCAL_TO_GLOBAL_DOF_TET\n"); exit(1);
    }
    return -1;
  }
  else return -1;
}
*/


long max_dim_elem(const long order_rot, const long order_grad)
{
  long rots[]  = {0,  6, 20, 45,  84};
  long grads[] = {0, 12, 30, 60, 105};
  return std::max( rots[order_rot], grads[order_grad]);
}
long max_dim_elem(bool rg, const long order_rot, const long order_grad)
{
  // basis functions associated with edge, face, and volu;
  // nodal functions associated with nodes are not counted here.
  long rots[]  = {0, 6, 14, 29, 53};
  long grads[] = {0, 6, 16, 31, 52};
  if (rg) return rots[order_rot];
  else    return grads[order_grad]+4;
}
long max_dim_face(long order_rot, long order_grad)
{
  long rots[]  = {0, 3,  8, 15, 24};
  long grads[] = {0, 6, 12, 20, 30};
  return std::max( rots[order_rot], grads[order_grad]);
}
long max_dim_face(bool rg, long order_rot, long order_grad)
{
  // basis functions associated with edge, face, and volu;
  // nodal functions associated with nodes are not counted here.
  long rots[]  = {0, 3, 5,  8, 12};
  long grads[] = {0, 3, 7, 12, 18};
  if (rg) return rots[order_rot];
  else    return grads[order_grad]+3;
}

void bi_get_face_dofs(long be_face_num,long dim, long *dofs,face_be *faces_be,element *elems,dof_edge *dof_edges,dof_face *dof_faces, dof_volu *dof_volus)
{
  long ielem      = faces_be[be_face_num].elem_num_fe;
  long local_face = faces_be[be_face_num].elem_face_fe;
  for(long mm = 0; mm<dim; ++mm) {
    long local_tet_dof = local_tri_to_local_tet_index(local_face,mm);
    dofs[mm] = local_to_global_dof_tet(elems[ielem],dof_edges,dof_faces,dof_volus,local_tet_dof,ielem);
  }
}


void assign_dofs(std::vector<element> &elms,std::vector<face> &faces, std::vector<edge> &edges,std::vector<dof_edge> &dof_edges, std::vector<dof_face> &dof_faces, std::vector<dof_volu> &dof_volus, long &num_dofs,long global_order_rot, long global_order_grad)
{
  // assign dofs here
  dof_edges.resize(edges.size());
  dof_faces.resize(faces.size());
  dof_volus.resize(elms.size());

  for (long i=0; i<elms.size(); ++i) {
    //dof_volus[i].free = 1;
    dof_volus[i].assigned = 0;
    for (long j=0; j<max_volu_rot_dim; ++j) dof_volus[i].r[j] = -1;
    for (long j=0; j<max_volu_grad_dim; ++j) dof_volus[i].g[j] = -1;
  }

  for (long i=0; i<faces.size(); ++i) {
    //dof_faces[i].free = (faces[i].pec==0);
    dof_faces[i].assigned = 0;
    for (long j=0; j<max_face_rot_dim; ++j) dof_faces[i].r[j] = -1;
    for (long j=0; j<max_face_grad_dim; ++j) dof_faces[i].g[j] = -1;
  }

  for (long i=0; i<edges.size(); ++i) {
    //dof_edges[i].free = (edges[i].pec==0);
    dof_edges[i].assigned = 0;
    dof_edges[i].w = -1;
    for (long j=0; j<max_edge_grad_dim; ++j) dof_edges[i].g[j] = -1;
  }

  num_dofs = 0;

#if 1
  for (long i=0; i<elms.size(); ++i) {
    //if (dof_volus[i].free && (!dof_volus[i].assigned)) {
    if (!dof_volus[i].assigned) {
      dof_assign_volu(global_order_rot,global_order_grad,num_dofs,dof_volus[i].r,dof_volus[i].g);
    }
    dof_volus[i].assigned = 1;

    for (long j=0; j<4; ++j) {
      long gl_face = elms[i].faces[j];
      //if (dof_faces[gl_face].free && (!dof_faces[gl_face].assigned)) {
      if (!dof_faces[gl_face].assigned) {
        dof_assign_face(global_order_rot,global_order_grad,num_dofs,dof_faces[gl_face].r,dof_faces[gl_face].g);
      }
      dof_faces[gl_face].assigned = 1;

      for (long k=0; k<3; ++k) {
        long gl_edge = elms[i].edges[f2e[j][k]];
        //if (dof_edges[gl_edge].free && (!dof_edges[gl_edge].assigned)) {
        if (!dof_edges[gl_edge].assigned) {
          dof_assign_edge(global_order_rot,global_order_grad,num_dofs,dof_edges[gl_edge].w,dof_edges[gl_edge].g);
        }
        dof_edges[gl_edge].assigned = 1;
      }
    }
  }
#else

  for (long i=0; i<elms.size(); ++i) {
    //if (dof_volus[i].free && (!dof_volus[i].assigned)) {
    if (!dof_volus[i].assigned) {
      dof_assign_volu(global_order_rot,global_order_grad,num_dofs,dof_volus[i].r,dof_volus[i].g);
    }
    dof_volus[i].assigned = 1;

    for (long j=0; j<4; ++j) {
      long gl_face = elms[i].faces[j];

      if (faces[gl_face].pec==1) continue;

      //if (dof_faces[gl_face].free && (!dof_faces[gl_face].assigned)) {
      if (!dof_faces[gl_face].assigned) {
        dof_assign_face(global_order_rot,global_order_grad,num_dofs,dof_faces[gl_face].r,dof_faces[gl_face].g);
      }
      dof_faces[gl_face].assigned = 1;

      for (long k=0; k<3; ++k) {
        long gl_edge = elms[i].edges[f2e[j][k]];
        //if (dof_edges[gl_edge].free && (!dof_edges[gl_edge].assigned)) {
        if (!dof_edges[gl_edge].assigned) {
          dof_assign_edge(global_order_rot,global_order_grad,num_dofs,dof_edges[gl_edge].w,dof_edges[gl_edge].g);
        }
        dof_edges[gl_edge].assigned = 1;
      }
    }
  }


  for (long i=0; i<elms.size(); ++i) {
     for (long j=0; j<4; ++j) {
      long gl_face = elms[i].faces[j];

      if (faces[gl_face].pec==0) continue;

      //if (dof_faces[gl_face].free && (!dof_faces[gl_face].assigned)) {
      if (!dof_faces[gl_face].assigned) {
        dof_assign_face(global_order_rot,global_order_grad,num_dofs,dof_faces[gl_face].r,dof_faces[gl_face].g);
      }
      dof_faces[gl_face].assigned = 1;

      for (long k=0; k<3; ++k) {
        long gl_edge = elms[i].edges[f2e[j][k]];
        //if (dof_edges[gl_edge].free && (!dof_edges[gl_edge].assigned)) {
        if (!dof_edges[gl_edge].assigned) {
          dof_assign_edge(global_order_rot,global_order_grad,num_dofs,dof_edges[gl_edge].w,dof_edges[gl_edge].g);
        }
        dof_edges[gl_edge].assigned = 1;
      }
    }
  }


#endif
  printf("num_dofs = %d\n",num_dofs);

}

