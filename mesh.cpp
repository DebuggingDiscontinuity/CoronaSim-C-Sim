#include "mesh.h"
#include "subs.h"
#include <stdio.h>
#include <cstdlib>
#include <map>
#include <memory.h>
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <complex>
#include <string>
#include <vector>
#include <map>
#include <set>
#include <vector>
#include <stdio.h>
#include <complex>
#include <iostream>
#include <fstream>
#include <string>

void find_extrima2(std::vector<node_be> &nodes, nym::Vector<double, 6> &bbox,long portid)
{
  // bbox: minX, maxX, minY, maxY, minZ, maxZ
  double minX, maxX, minY, maxY, minZ, maxZ;
  minX = std::numeric_limits<double>::max();
  minY = std::numeric_limits<double>::max();
  minZ = std::numeric_limits<double>::max();
  maxX = -minX;
  maxY = -minY;
  maxZ = -minZ;
  for(long i=0; i<nodes.size(); ++i){
    if (nodes[i].port != portid) continue;
    if (nodes[i].coords[0] < minX) minX = nodes[i].coords[0];
    if (nodes[i].coords[1] < minY) minY = nodes[i].coords[1];
    if (nodes[i].coords[2] < minZ) minZ = nodes[i].coords[2];

    if (nodes[i].coords[0] > maxX) maxX = nodes[i].coords[0];
    if (nodes[i].coords[1] > maxY) maxY = nodes[i].coords[1];
    if (nodes[i].coords[2] > maxZ) maxZ = nodes[i].coords[2];
  }
  bbox = minX, maxX, minY, maxY, minZ, maxZ;
}
void find_extrima(std::vector<node> &nodes, nym::Vector<double, 6> &bbox)
{
  // bbox: minX, maxX, minY, maxY, minZ, maxZ
  double minX, maxX, minY, maxY, minZ, maxZ;
  minX = std::numeric_limits<double>::max();
  minY = std::numeric_limits<double>::max();
  minZ = std::numeric_limits<double>::max();
  maxX = -minX;
  maxY = -minY;
  maxZ = -minZ;
  for(long i=0; i<nodes.size(); ++i){
    if (nodes[i].coords[0] < minX) minX = nodes[i].coords[0];
    if (nodes[i].coords[1] < minY) minY = nodes[i].coords[1];
    if (nodes[i].coords[2] < minZ) minZ = nodes[i].coords[2];

    if (nodes[i].coords[0] > maxX) maxX = nodes[i].coords[0];
    if (nodes[i].coords[1] > maxY) maxY = nodes[i].coords[1];
    if (nodes[i].coords[2] > maxZ) maxZ = nodes[i].coords[2];
  }
  bbox = minX, maxX, minY, maxY, minZ, maxZ;
}

void check_ordered_edge_direction_c_(long *n1, long *n2, node *nodes, long *opp)
{
  double *p1 = nodes[*n1].coords;
  double *p2 = nodes[*n2].coords;
  if ( (p1[0]-p2[0]) < -1e-6 ) {
    *opp = 0;
    return;
  } else if ((p2[0]-p1[0]) < -1e-6) {
    *opp = 1;
    return;
  } else {
    if ( (p1[1]-p2[1]) < -1e-6 ) {
      *opp = 0;
      return;
    } else if ((p2[1]-p1[1]) < -1e-6) {
      *opp = 1;
      return;
    } else {
      if ( (p1[2]-p2[2]) < -1e-6 ) {
        *opp = 0;
        return;
      } else if ((p2[2]-p1[2]) < -1e-6) {
        *opp = 1;
        return;
      } else {
        printf("ERROR: TWO NODES OF A EDGE CAN NOT BE THE SAME:\n");
      }
    }
  }
}

void sort_node_by_coords_c_(long *v,node *nodes) // 4
{
  for (long i=0; i<3;++i) {
    for (long j=i+1; j<4; ++j) {
      long opp = 0;
      long ii = v[i], jj=v[j];
      check_ordered_edge_direction_c_(&ii,&jj,nodes,&opp);
      if (opp == 1) std::swap(v[i],v[j]);
    }
  }
}

long assign_port_bc(long f1, long f2, long f3)
{
  if ((f1==f2) && (f2==f3)) return f1;
  return -1; // not a port
}

long assign_volt_bc(long f1, long f2, long f3)
{
  if ((f1==f2) && (f2==f3)) return f1;
  return 0; // not a voltage port
}

// ATTENTION
// to run this correctly, we need each volume a unique ID:::::
/*
bool dummy_face2(const long iface, std::vector<std::vector<long> > &face_2_elem, element *elems)
{
  bool flag = false;
  if (face_2_elem[iface].size() > 1) {
    long e1 = face_2_elem[iface][0];
    long e2 = face_2_elem[iface][1];
    if (elems[e1].domain_id == elems[e2].domain_id) flag = true;
  }
  return flag;
}
*/

// this is the best one I have...
//void main_pre(const std::string meshfile,std::vector<node> &nodes, std::vector<element> &elms,std::vector<face> &faces, std::vector<edge> &edges,
//    std::vector<face_be> &faces_be, std::vector<edge_be> &edges_be, std::vector<node_be> &nodes_be,std::map<tuplez<long>, long> &edge_2_num,double scaleFac)
void main_pre(const std::string meshfile,std::vector<node> &nodes, std::vector<face> &faces, std::vector<long> &face_domain2idx, double scaleFac)
{
  // read unv file
  std::string suff;
  long fileNameSize = meshfile.size();
  if (fileNameSize > 4 && meshfile.substr(fileNameSize - 4) == ".unv") suff = "";
  else suff = ".unv";
  std::string fileName = meshfile + suff;
  std::cout << "\nReading " << fileName << std::endl;

  std::ifstream ifs(fileName.c_str(), std::ios_base::in);

  if (!ifs.is_open()) {
    std::cout << "Error: cannot find " << fileName << std::endl;
    exit(1);
  }
  const char coord_key[] = {' ', ' ', '2','4','1','1'},
             bc_key[]    = {' ', ' ', '2','4','7','7'},
             bc2_key[]   = {' ', ' ', '2','4','2','8'},
             elem_key[]  = {' ', ' ', '2','4','1','2'};
  const long bufSize = 256;
  char buf[bufSize];

  // find coord_key
  while ( !ifs.eof() ) {
    memset(buf,'\0',bufSize);
    ifs.getline(buf,bufSize,'\n');
    if ( strncmp(buf, coord_key,6)==0 ) break;
  }

  std::map<long,long> xm;
  // read nodes
  long inum = 0, n, n2, domain_id;
  while ( !ifs.eof() ) {
    ++inum;
    ifs >> n;
    if (n < 0) break;

    //if (inum != n) { printf("ERROR: node num is not continuous -> %d, %d\n", inum, n); exit(1); }
    xm.insert(std::make_pair(n,inum));

    for (long i=0; i<3; ++i) ifs >> n;

    //printf("inum = %d\n",inum);

    node nd;
    nd.init();
    ifs >> nd.coords[0] >> nd.coords[1] >> nd.coords[2];
    nd.pupil   = true;
    nd.lyot    = false;
    nd.res_out = true;

    // scale:
    for (long i=0; i<3; ++i) nd.coords[i] *= scaleFac;

    nodes.push_back(nd); // push back the new node
  }


  // find elem_key
  while ( !ifs.eof() ) {
    memset(buf,'\0',bufSize);
    ifs.getline(buf,bufSize,'\n');
    if ( strncmp(buf, elem_key,6)==0  ) break;
  }

  // read triangular elem
  std::multiset<face> faceMultiset;
  long xt[6];
  while ( !ifs.eof() ) {
    ifs >> n; // original index
    if (n < 0) break;

    // Read block id
    ifs >> n2 >> domain_id;
    for (long i=0; i<3; ++i) ifs >> n2;
    for (long i=0; i<6; ++i) {
      ifs >> xt[i];
      xt[i] = xm[xt[i]]; // map to new node
    }
    face face_elem;
    face_elem.origin_idx = n - 1;
    face_elem.domain_id  = domain_id;
    face_elem.pupil      = true;
    face_elem.lyot       = false;
    face_elem.res_out    = true;
    //face_elem.internal  = 0;

    for (long i=0; i<6; ++i) face_elem.nodes[i] = xt[i]-1;  // make the node start from 0
    faceMultiset.insert(face_elem);
  }

  faces.resize(faceMultiset.size());
  long cnt = 0;
  std::vector<long> face_index; face_index.resize(faceMultiset.size());
  for (std::multiset<face>::iterator itset = faceMultiset.begin(); itset != faceMultiset.end(); ++ itset) {
    faces[cnt] = *itset;
    face_index[itset->origin_idx] = cnt; //cnt is the new index
    ++cnt;
  }

  face_domain2idx.push_back(0);
  long domainId = faces[0].domain_id;
  if (domainId != 1) {std::cout<<"\n\nDomain ID error -- "<<domainId<<std::endl<<std::endl; exit(0);}
  for (long ii = 1; ii < faces.size(); ++ ii) {
    if (faces[ii].domain_id > domainId) {
      domainId = faces[ii].domain_id;
      face_domain2idx.push_back(ii);
      if (domainId != face_domain2idx.size()) {std::cout<<"\n\nDomain ID error -- "<<domainId<<std::endl<<std::endl; exit(0);}
    }
  }
  face_domain2idx.push_back(faces.size());

  std::vector<std::string> bcnames;
  std::vector<std::vector<int> > bcs;
  std::string tmpStr;
  std::vector<int> tmpVec2;
  // read group
  while ( !ifs.eof() ) {
    memset(buf,'\0',bufSize);
    ifs.getline(buf,bufSize,'\n');
    if ( strncmp(buf, bc2_key,6)==0  ) break; // end of BC

    if ( strncmp(buf, bc_key,6)==0  ) { // start BC reading
      for (int i=0; i<8; ++i) ifs >> n;
      ifs >> tmpStr;
      bcnames.push_back(tmpStr);
      //std::cout << tmpStr << std::endl;

      tmpVec2.resize(n);
      for (int i=0; i<n; ++i) {
        for (int j=0; j<2; ++j) ifs >> n2;
        tmpVec2[i] = n2 - 1; // face index
        for (int j=0; j<2; ++j) ifs >> n2;
      }
      bcs.push_back(tmpVec2);
    }
  }
  ifs.close();

  // process group
  bool bcFlag = false;
  for (int i = 0; i < bcnames.size(); ++i) {
    if (bcnames[i] == "LYOT") {
      bcFlag = true;
      for(std::vector<int>::iterator x=bcs[i].begin(), xe=bcs[i].end(); x!=xe; ++x) {
        long idx = face_index[*x]; // get the new index
        faces[idx].lyot = true;
        nodes[faces[idx].nodes[0]].lyot = true;
        nodes[faces[idx].nodes[1]].lyot = true;
        nodes[faces[idx].nodes[2]].lyot = true;
        nodes[faces[idx].nodes[3]].lyot = true;
        nodes[faces[idx].nodes[4]].lyot = true;
        nodes[faces[idx].nodes[5]].lyot = true;
      }
    }
  }
  if (!bcFlag) {
    for(long idx = 0; idx < faces.size(); ++idx) {
      faces[idx].lyot = true;
      nodes[faces[idx].nodes[0]].lyot = true;
      nodes[faces[idx].nodes[1]].lyot = true;
      nodes[faces[idx].nodes[2]].lyot = true;
      nodes[faces[idx].nodes[3]].lyot = true;
      nodes[faces[idx].nodes[4]].lyot = true;
      nodes[faces[idx].nodes[5]].lyot = true;
    }
  }

  std::cout << std::endl;
  std::cout << "num of nodes:   \t" << nodes.size() << std::endl;
  std::cout << "num of elements:\t" << faces.size() << std::endl;
  std::cout << "num of domains: \t" << face_domain2idx.size()-1 << std::endl;

  std::vector<nym::Vector<long,2> > node_label(nodes.size());
  #pragma omp parallel for default(none) shared(nodes,node_label) schedule(guided) num_threads(maxNumThreads)
  for (long ii = 0; ii < nodes.size(); ++ ii) node_label[ii] = 0, 0;

  for (long ii = 0; ii < faces.size(); ++ ii) {
    if (faces[ii].pupil) {
      node_label[faces[ii].nodes[0]][0] = 1;
      node_label[faces[ii].nodes[1]][0] = 1;
      node_label[faces[ii].nodes[2]][0] = 1;
      node_label[faces[ii].nodes[3]][0] = 1;
      node_label[faces[ii].nodes[4]][0] = 1;
      node_label[faces[ii].nodes[5]][0] = 1;
    }
    else {
      node_label[faces[ii].nodes[0]][1] = 1;
      node_label[faces[ii].nodes[1]][1] = 1;
      node_label[faces[ii].nodes[2]][1] = 1;
      node_label[faces[ii].nodes[3]][1] = 1;
      node_label[faces[ii].nodes[4]][1] = 1;
      node_label[faces[ii].nodes[5]][1] = 1;
    }
  }

  #pragma omp parallel for default(none) shared(node_label,nodes) schedule(guided) num_threads(maxNumThreads)
  for (long ii = 0; ii < nodes.size(); ++ ii) {
    if (node_label[ii][0]+node_label[ii][1] == 2)
      nodes[ii].boundary = true;
    else
      nodes[ii].boundary = false;
  }

  // complete face info
  for (long i = 0; i < faces.size(); ++i) {
    for (long j = 0; j < 3; ++j) faces[i].vertices[j]      = faces[i].nodes[t_l2v[j]];
    for (long j = 0; j < 3; ++j) faces[i].edge_midnodes[j] = faces[i].nodes[t_l2m[j]];
  }

}


