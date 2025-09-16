#ifndef __MESH__
#define __MESH__
#include <vector>
#include <stdio.h>
#include <map>
#include "tinyvec.h"
#include "subs.h"


struct element {
  long domain_id;
  long nodes[10];
  long vertices[4];
  long edge_midnodes[6];
  long edges[6];
  long faces[4];
  //bool has_pec;

  void print_info() const
  {
    printf("element info:\n");
    printf("  faces: %d, %d, %d, %d\n", faces[0], faces[1], faces[2], faces[3]);
    printf("  vertices: %d, %d, %d, %d\n", vertices[0], vertices[1], vertices[2], vertices[3]);
    printf("  edges: %d, %d, %d, %d, %d, %d\n", edges[0], edges[1], edges[2], edges[3], edges[4], edges[5]);
  }
};


struct node {
  double coords[3];
  bool boundary;
  bool pupil;
  bool lyot;
  bool res_out;
  long node_num_be;
  //long pec;
  //long pmc;
  //long tan;
  //long abc;
  //long volt1;
  //long volt0;
  //long eva1;
  //long eva2;
  //long port;
  //long rcs;

  void init()
  {
    node_num_be = -1;
    pupil    = false;
    lyot     = false;
    res_out  = false;
    boundary = false;
    //abc = 0;
    //volt1 = 0;
    //volt0 = 0;
    //eva1 = 0;
    //eva2 = 0;
    //pec = 0;
    //pmc = 0;
    //tan = 0;
    //port = -1;
    //rcs = -1;
    for (long i=0; i<3; ++i) coords[i] = 0;
  }

  //void print()
  //{
  //  printf("abc, pec, volt1, volt0, port, coords: %d, %d, %d, %d, %f, %f, %f\n",abc,pec,volt1,volt0,port,coords[0],coords[1],coords[2]);
  //}
};

struct edge {
  long nodes[2];
  long midnodes[1];
  //long tree;
  bool boundary;
  bool pupil;
  long pec;
  //long pmc;
  //long tan;
  //long abc;
  //long volt1;
  //long volt0;
  //long eva1;
  //long eva2;
  //long port;
  //long rcs;
  long edge_num_be;

  void print()
  {
    std::cout << nodes[0] << '\t' << nodes[1] << std::endl;
  }
};

class face {

public:
  long  origin_idx;
  long  domain_id;
  bool  pupil;
  bool  lyot;
  bool  res_out;
  long  nodes[6];
  long  vertices[3];
  long  edge_midnodes[3];
  //long edges[3];
  //long pec;
  //long aptr;
  //long internal;
  //long pmc;
  //long tan;
  //long bi;
  //long volt;
  //long port;
  //long rcs;
  //long face_num_be;

  //void print()
  //{
  //  std::cout << nodes[0] << '\t' << nodes[1] << '\t' << nodes[2] << std::endl;
  //}

public:

  inline bool operator< (const face& F) const
  {
    if (domain_id < F.domain_id) return true;
    else                         return false;
  }

  inline face& operator= (const face& F)
  {
    domain_id = F.domain_id;
    pupil     = F.pupil;
    lyot      = F.lyot;
    res_out   = F.res_out;
    for (int ii = 0; ii < 6; ++ ii) nodes[ii]         = F.nodes[ii];
    for (int ii = 0; ii < 3; ++ ii) vertices[ii]      = F.vertices[ii];
    for (int ii = 0; ii < 3; ++ ii) edge_midnodes[ii] = F.edge_midnodes[ii];

    return *this;
  }

};

struct face_be
{
  long nodes[3];
  long edges[3];
  long elem_num_fe;
  long elem_face_fe;
  long face_num_fe;
  long pec;
  long port;
};

struct edge_be
{
  long nodes[2];
  long midnodes[1];
  long edge_num_fe;
  long pec;
  long aptr;
  long face_internal;
  long face_external;
  long face_external_edge_local;
  long face_internal_edge_local;
  long normal_sign;
  std::vector<long> tsign; // sign of basis function in the tangetial direction
  long port;
};

struct node_be
{
  double coords[3];
  std::vector<long> edges;
  long node_num_fe;
  long end_node;
  long pec;
  long aptr;
  long junc;
  long port;
};

void find_extrima2(std::vector<node_be> &nodes, nym::Vector<double, 6> &bbox,long portid);
void find_extrima(std::vector<node> &nodes, nym::Vector<double, 6> &bbox);
void check_ordered_edge_direction_c_(long *n1, long *n2, node *nodes, long *opp);
void sort_node_by_coords_c_(long *v,node *nodes); // 4

void main_pre(const std::string meshfile,std::vector<node> &nodes, std::vector<face> &faces, std::vector<long> &face_domain2idx, double scaleFac);

//void main_pre(const std::string meshfile,std::vector<node> &nodes, std::vector<face> &faces, std::vector<edge> &edges,
//              std::vector<node_be> &nodes_be, std::vector<edge_be> &edges_be, double scaleFac);

//void main_pre(const std::string meshfile,std::vector<node> &nodes, std::vector<element> &elms,std::vector<face> &faces, std::vector<edge> &edges,
//    std::vector<face_be> &faces_be, std::vector<edge_be> &edges_be, std::vector<node_be> &nodes_be,std::map<tuplez<long>, long> &edge_2_num,double scaleFac);

#endif
