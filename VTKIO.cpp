
#include <vector>
#include "VTK_Wrap.h"
#include "VTKIO.h"


VtkIO::VtkIO()
{
  flagMbr     = true;
  //flagTempMbr = true;
  flagXMLMbr          = true;
  eigMbr              = vtkSmartPointer<vtkDoubleArray>::New();
  faceXMLMbr          = vtkSmartPointer<vtkQuadraticTriangle>::New();
  nodeXMLMbr          = vtkSmartPointer<vtkPoints>::New();
  elemXMLMbr          = vtkSmartPointer<vtkCellArray>::New();
  unstructuredGridMbr = vtkSmartPointer<vtkUnstructuredGrid>::New();
  XMLWriterMbr        = vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();
}

//============================================================
void VtkIO::VTKOutNode(const char* fileName, std::vector<node>& nodeIpt, std::vector<face>& faceIpt,
                       const char * const * varnames, float ** fieldVal, long numExport)
{
  long nNode = nodeIpt.size();
  long nFace = faceIpt.size();

  if (flagMbr)
  {
    flagMbr = false;

    long numnodes;
    numnodes = 3;
    nodeMbr.resize(numnodes*nNode);

    for (long nIdx = 0; nIdx < nNode; ++ nIdx) {
      nodeMbr[numnodes*nIdx  ] = nodeIpt[nIdx].coords[0];
      nodeMbr[numnodes*nIdx+1] = nodeIpt[nIdx].coords[1];
      nodeMbr[numnodes*nIdx+2] = nodeIpt[nIdx].coords[2];
    }

    numnodes = 6;

    elemMbr.resize(numnodes*nFace);
    typeMbr.resize(nFace);
    for (long eIdx = 0; eIdx < nFace; ++ eIdx) {
      elemMbr[numnodes*eIdx  ] = faceIpt[eIdx].vertices[0];  // 0-based
      elemMbr[numnodes*eIdx+1] = faceIpt[eIdx].vertices[1];
      elemMbr[numnodes*eIdx+2] = faceIpt[eIdx].vertices[2];

      elemMbr[numnodes*eIdx+3] = faceIpt[eIdx].edge_midnodes[0];
      elemMbr[numnodes*eIdx+4] = faceIpt[eIdx].edge_midnodes[1];
      elemMbr[numnodes*eIdx+5] = faceIpt[eIdx].edge_midnodes[2];

      typeMbr[eIdx] = 22; // 5: VISIT_TRIANGLE; 22: VISIT_QUADRATIC_TRIANGLE
    }
  }

  // Output to VTK writer
  long binary = 1; // 0:ASCII; 1:BINARY
  long nVar = numExport;
  std::vector<long> varDim; varDim.resize(nVar);
  std::vector<long> Center; Center.resize(nVar);

  for (long ii=0; ii<numExport; ++ii) {
    varDim[ii] = 1;
    Center[ii] = 1;
  }

  write_unstructured_mesh(fileName, binary, nNode, nodeMbr.data(), nFace, typeMbr.data(), elemMbr.data(),
                          nVar, varDim.data(), Center.data(), varnames, fieldVal);

}

//============================================================

void VtkIO::XMLDensityOutHighOrder(bool flag, const char* fileName, double eigenValue,
                                   node* nodeIpt, long nNode, face* faceIpt, long nFace,
                                   const char * const * varnames, float ** fieldVal, long numExport)
{
  //long nNode = nodeIpt.size();
  //long nFace = faceIpt.size();
  long nVar  = numExport;

  if (flagXMLMbr)
  {
    flagXMLMbr = false;

    if (flag) {
      eigMbr->SetName("EigenValue");
      eigMbr->SetNumberOfTuples(1);
    }

    double x, y, z;
    for (long nIdx = 0; nIdx < nNode; ++ nIdx) {
      x = nodeIpt[nIdx].coords[0];
      y = nodeIpt[nIdx].coords[1];
      z = nodeIpt[nIdx].coords[2];
      nodeXMLMbr->InsertNextPoint( x, y, z );
    }

    for (long eIdx = 0; eIdx < nFace; ++ eIdx) {
      faceXMLMbr->GetPointIds()->SetId(0, faceIpt[eIdx].vertices[0]);
      faceXMLMbr->GetPointIds()->SetId(1, faceIpt[eIdx].vertices[1]);
      faceXMLMbr->GetPointIds()->SetId(2, faceIpt[eIdx].vertices[2]);

      faceXMLMbr->GetPointIds()->SetId(3, faceIpt[eIdx].edge_midnodes[0]);
      faceXMLMbr->GetPointIds()->SetId(4, faceIpt[eIdx].edge_midnodes[1]);
      faceXMLMbr->GetPointIds()->SetId(5, faceIpt[eIdx].edge_midnodes[2]);

      elemXMLMbr->InsertNextCell(faceXMLMbr);
    }

    unstructuredGridMbr->SetPoints(nodeXMLMbr);
    unstructuredGridMbr->SetCells(VTK_QUADRATIC_TRIANGLE, elemXMLMbr);
  }

  // EigenFunction

  std::vector<vtkSmartPointer<vtkDoubleArray> > eigenFunc;
  eigenFunc.resize(nVar);

  eigenFunc[0] = vtkSmartPointer<vtkDoubleArray>::New();
  eigenFunc[0]->SetNumberOfComponents(1);
  eigenFunc[0]->SetName(varnames[0]);
  for (long jj = 0; jj < nNode; ++ jj) eigenFunc[0]->InsertNextValue(fieldVal[0][jj]);
  unstructuredGridMbr->GetPointData()->SetScalars(eigenFunc[0]);

  for (int ii = 1; ii < nVar; ++ ii) {
    eigenFunc[ii] = vtkSmartPointer<vtkDoubleArray>::New();
    eigenFunc[ii]->SetNumberOfComponents(1);
    eigenFunc[ii]->SetName(varnames[ii]);
    for (long jj = 0; jj < nNode; ++ jj) eigenFunc[ii]->InsertNextValue(fieldVal[ii][jj]);
    unstructuredGridMbr->GetPointData()->AddArray(eigenFunc[ii]);
  }

  unstructuredGridMbr->GetPointData()->SetActiveScalars(eigenFunc[0]->GetName());

  if (flag) {
    eigMbr->SetTuple1(0, eigenValue);
    unstructuredGridMbr->GetFieldData()->AddArray(eigMbr);
  }

  // Write file
  char full_filename[1024];
  if (strstr(fileName, ".vtu") != NULL)
  {
    strcpy(full_filename, fileName);
  }
  else
  {
    sprintf(full_filename, "%s.vtu", fileName);  // add suffix
  }

  XMLWriterMbr->SetFileName(full_filename);
#if VTK_MAJOR_VERSION <= 5
  XMLWriterMbr->SetInput(unstructuredGridMbr);
#else
  XMLWriterMbr->SetInputData(unstructuredGridMbr);
#endif
  XMLWriterMbr->SetDataModeToAppended();
  XMLWriterMbr->SetByteOrderToLittleEndian();
  //XMLWriterMbr->SetCompressorTypeToNone();
  XMLWriterMbr->SetCompressorTypeToZLib();
  //XMLWriterMbr->EncodeAppendedDataOn();
  XMLWriterMbr->EncodeAppendedDataOff();
  XMLWriterMbr->Write();

}

//============================================================

//============================================================


#if false

//============================================================
void VtkIO::VTKOutCell(const char* fileName,
                       PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet, Array1d<long>  &tetraIpt,
                       const char * const * varnames, float ** fieldVal)
{
  long nNode = nodeSet->GetNoNum();
  long nElem = tetraIpt.GetRowNum();

  if (flagMbr)
  {
    flagMbr = false;

    long numnodes;
    numnodes = 3;
    nodeMbr.resize(numnodes*nNode);

    for (long nIdx = 0; nIdx < nNode; nIdx ++)
    {
      nodeMbr[numnodes*nIdx  ] = nodeSet->GetX( nIdx );
      nodeMbr[numnodes*nIdx+1] = nodeSet->GetY( nIdx );
      nodeMbr[numnodes*nIdx+2] = nodeSet->GetZ( nIdx );
    }

    numnodes = 4;

    elemMbr.resize(numnodes*nElem);
    typeMbr.resize(nElem);
    for (long eleIdx = 0; eleIdx < nElem; eleIdx ++)
    {
      Array1d < long >  noTmp;
      noTmp = tetSet->GetNodes(tetraIpt[eleIdx]);
      elemMbr[numnodes*eleIdx  ] = noTmp[0];  // 0-based
      elemMbr[numnodes*eleIdx+1] = noTmp[1];
      elemMbr[numnodes*eleIdx+2] = noTmp[2];
      elemMbr[numnodes*eleIdx+3] = noTmp[3];

      typeMbr[eleIdx] = 10;
    }
  }

  // Output to VTK writer
  long binary = 1; // 0:ASCII; 1:BINARY
  long nVar = 2;
  long varDim[2];
  long Center[2];

  varDim[0] = 3;
  Center[0] = 0;

  varDim[1] = 1;
  Center[1] = 0;

  write_unstructured_mesh(fileName, binary, nNode, nodeMbr.data(), nElem, typeMbr.data(), elemMbr.data(),
                          nVar, varDim, Center, varnames, fieldVal);
  //flog_GLO<<"\n\nVTK data exported!\n"<<endl;

}


//============================================================
void VtkIO::VTKTemperatureOutNode(const char* fileName,
                       PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet,
                       map<long,long> &nodesIpt, Array1d<long>  &tetraIpt,
                       const char * const * varnames, float ** fieldVal)
{
  long nNode = nodesIpt.size();
  long nElem = tetraIpt.GetRowNum();

  if (flagTempMbr)
  {
    flagTempMbr = false;

    long numnodes;
    numnodes = 3;
    nodeTempMbr.resize(numnodes*nNode);

    long nIdx, cnt = 0;
    map<long,long>::iterator nB,nE,nP;
    nB = nodesIpt.begin();
    nE = nodesIpt.end();
    for (nP = nB; nP != nE; ++ nP)
    {
      nIdx = nP->first;
      nodeTempMbr[numnodes*cnt  ] = nodeSet->GetX( nIdx );
      nodeTempMbr[numnodes*cnt+1] = nodeSet->GetY( nIdx );
      nodeTempMbr[numnodes*cnt+2] = nodeSet->GetZ( nIdx );
      ++ cnt;
    }

    numnodes = 4;

    elemTempMbr.resize(numnodes*nElem);
    typeTempMbr.resize(nElem);
    for (long eleIdx = 0; eleIdx < nElem; eleIdx ++)
    {
      Array1d < long >  noTmp;
      noTmp = tetSet->GetNodes(tetraIpt[eleIdx]);
      elemTempMbr[numnodes*eleIdx  ] = nodesIpt[noTmp[0]];  // 0-based
      elemTempMbr[numnodes*eleIdx+1] = nodesIpt[noTmp[1]];
      elemTempMbr[numnodes*eleIdx+2] = nodesIpt[noTmp[2]];
      elemTempMbr[numnodes*eleIdx+3] = nodesIpt[noTmp[3]];

      typeTempMbr[eleIdx] = 10; // Linear Tet; if 24: Quadratic Tet
    }
  }

  // Output to VTK writer
  long binary = 1; // 0:ASCII; 1:BINARY
  long nVar = 1;
  vector<long> varDim;
  varDim.resize(nVar);
  vector<long> Center;
  Center.resize(nVar);

  varDim[0] = 1;
  Center[0] = 1;

  write_unstructured_mesh(fileName, binary, nNode, nodeTempMbr.data(), nElem, typeTempMbr.data(), elemTempMbr.data(),
                          nVar, varDim.data(), Center.data(), varnames, fieldVal);
  //flog_GLO<<"\n\nVTK data exported!\n"<<endl;

}


//============================================================
void VtkIO::VTKErmsNode(const char* fileName, double physicalTimeIpt,
                        PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet,
                        map<long,long> &nodesIpt, Array1d<long>  &tetraIpt,
                        float * fieldVal)
{
  long nNode = nodesIpt.size();
  long nElem = tetraIpt.GetRowNum();

  if (flagMbr)
  {
    flagMbr = false;

    long numnodes;
    numnodes = 3;
    nodeMbr.resize(numnodes*nNode);

    long nIdx, cnt = 0;
    map<long,long>::iterator nB,nE,nP;
    nB = nodesIpt.begin();
    nE = nodesIpt.end();
    for (nP = nB; nP != nE; ++ nP)
    {
      nIdx = nP->first;
      nodeMbr[numnodes*cnt  ] = nodeSet->GetX( nIdx );
      nodeMbr[numnodes*cnt+1] = nodeSet->GetY( nIdx );
      nodeMbr[numnodes*cnt+2] = nodeSet->GetZ( nIdx );
      ++ cnt;
    }

    numnodes = 4;

    elemMbr.resize(numnodes*nElem);
    typeMbr.resize(nElem);
    for (long eleIdx = 0; eleIdx < nElem; eleIdx ++)
    {
      Array1d < long >  noTmp;
      noTmp = tetSet->GetNodes(tetraIpt[eleIdx]);
      elemMbr[numnodes*eleIdx  ] = nodesIpt[noTmp[0]];  // 0-based
      elemMbr[numnodes*eleIdx+1] = nodesIpt[noTmp[1]];
      elemMbr[numnodes*eleIdx+2] = nodesIpt[noTmp[2]];
      elemMbr[numnodes*eleIdx+3] = nodesIpt[noTmp[3]];

      typeMbr[eleIdx] = 10; // Linear Tet; if 24: Quadratic Tet
    }
  }

  // Output to VTK writer
  long binary = 1; // 0:ASCII; 1:BINARY
  long nVar = 1;
  vector<long> varDim; varDim.resize(nVar);
  vector<long> Center; Center.resize(nVar);

  vector<const char*> export_name;export_name.resize(nVar);
  vector<string> nameStr; nameStr.resize(nVar);

  string export_name_string = "E_rms";
  nameStr[0] = export_name_string;

  varDim[0] = 1; //scalar
  Center[0] = 1; //point-based
  export_name[0] = nameStr[0].c_str();

  write_unstructured_mesh(fileName, binary, nNode, nodeMbr.data(), nElem, typeMbr.data(), elemMbr.data(),
                          nVar, varDim.data(), Center.data(), export_name.data(), &fieldVal);
  //flog_GLO<<"\n\nVTK data exported!\n"<<endl;

}

//============================================================
/*
void VtkIO::VTKOutNode(const char* fileName,
                       PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet,
                       map<long,long> &nodesIpt, map<long,long> &edgesIpt, Array1d<Vector3d> &edgeCenterIpt,
                       Array1d<long>  &tetraIpt, const char * const * varnames, float ** fieldVal)
{
  long nNode = nodesIpt.size();
  long nEdge = edgesIpt.size();
  long nElem = tetraIpt.GetRowNum();

  float *coords;
  long *Connectivity;
  long *elemTypes;

  if (flagMbr)
  {
    flagMbr = false;

    long numnodes;
    numnodes = 3;
    coords = new float[numnodes*(nNode+nEdge)];

    long nIdx, cnt = 0;
    map<long,long>::iterator nB,nE,nP;
    nB = nodesIpt.begin();
    nE = nodesIpt.end();
    for (nP = nB; nP != nE; ++ nP)
    {
      nIdx = nP->first;
      coords[numnodes*cnt  ] = nodeSet->GetX( nIdx );
      coords[numnodes*cnt+1] = nodeSet->GetY( nIdx );
      coords[numnodes*cnt+2] = nodeSet->GetZ( nIdx );
      ++ cnt;
    }

    for (long ii = 0; ii < nEdge; ++ ii)
    {
      coords[numnodes*cnt  ] = edgeCenterIpt[ii].Get(0);
      coords[numnodes*cnt+1] = edgeCenterIpt[ii].Get(1);
      coords[numnodes*cnt+2] = edgeCenterIpt[ii].Get(2);
      ++ cnt;
    }

    numnodes = 10;

    Connectivity = new long[numnodes*nElem];
    elemTypes = new long[nElem];
    for (long eleIdx = 0; eleIdx < nElem; eleIdx ++)
    {
      Array1d < long >  noTmp;
      noTmp = tetSet->GetNodes(tetraIpt[eleIdx]);
      Connectivity[numnodes*eleIdx  ] = nodesIpt[noTmp[0]];  // 0-based
      Connectivity[numnodes*eleIdx+1] = nodesIpt[noTmp[1]];
      Connectivity[numnodes*eleIdx+2] = nodesIpt[noTmp[2]];
      Connectivity[numnodes*eleIdx+3] = nodesIpt[noTmp[3]];

      TetElem *pTet;
      Array1d<long> *tetEdge;
      pTet = &(tetSet->eListMbr[tetraIpt[eleIdx]]);
      tetEdge = &(pTet->edgeMbr);
      Connectivity[numnodes*eleIdx+4] = edgesIpt[(*tetEdge)[0]]+nNode;  // 0-based
      Connectivity[numnodes*eleIdx+5] = edgesIpt[(*tetEdge)[1]]+nNode;
      Connectivity[numnodes*eleIdx+6] = edgesIpt[(*tetEdge)[2]]+nNode;
      Connectivity[numnodes*eleIdx+7] = edgesIpt[(*tetEdge)[3]]+nNode;
      Connectivity[numnodes*eleIdx+8] = edgesIpt[(*tetEdge)[4]]+nNode;
      Connectivity[numnodes*eleIdx+9] = edgesIpt[(*tetEdge)[5]]+nNode;

      elemTypes[eleIdx] = 24; // Quadratic Tet; if 10: Linear Tet
    }
  }

  // Output to VTK writer
  long binary = 1; // 0:ASCII; 1:BINARY
  long nVar = 2;
  long varDim[2];
  long Center[2];

  varDim[0] = 3;
  Center[0] = 1;

  varDim[1] = 1;
  Center[1] = 1;

  write_unstructured_mesh(fileName, binary, nNode+nEdge, nodeMbr.data(), nElem, typeMbr.data(), elemMbr.data(), nVar, varDim, Center, varnames, fieldVal);
  //flog_GLO<<"\n\nVTK data exported!\n"<<endl;

  delete[] coords;
  delete[] Connectivity;
  delete[] elemTypes;

}
*/


//============================================================

void VtkIO::VTKDensityOutHighOrder(const char* fileName, PointerCount < NodeSet > nodeSet,
                                   PointerCount < TetSet > tetSet, long nVar, vector<float *> &fieldVal)
{
  long nNode = nodeSet->GetNoNum();
  long nElem = tetSet->numElMbr;

  if (flagMbr)
  {
    flagMbr = false;

    long numnodes;
    numnodes = 3;
    nodeMbr.resize(numnodes*nNode);
    for (long cnt = 0; cnt < nNode; ++ cnt)
    {
      nodeMbr[numnodes*cnt  ] = nodeSet->GetX( cnt );
      nodeMbr[numnodes*cnt+1] = nodeSet->GetY( cnt );
      nodeMbr[numnodes*cnt+2] = nodeSet->GetZ( cnt );
    }

    numnodes = 4;
    elemMbr.resize(numnodes*nElem);
    typeMbr.resize(nElem);
    for (long eleIdx = 0; eleIdx < nElem; ++ eleIdx)
    {
      Array1d < long >  noTmp;
      noTmp = tetSet->GetNodes(eleIdx);
      elemMbr[numnodes*eleIdx  ] = noTmp[0];  // 0-based
      elemMbr[numnodes*eleIdx+1] = noTmp[1];
      elemMbr[numnodes*eleIdx+2] = noTmp[2];
      elemMbr[numnodes*eleIdx+3] = noTmp[3];

      typeMbr[eleIdx] = 10; // Linear Tet; if 24: Quadratic Tet
    }
  }

  // Output to VTK writer
  long binary = 1; // 0:ASCII; 1:BINARY

  vector<long> varDim;
  vector<long> Center;
  vector<const char*> export_name;
  vector<string> nameStr;

  varDim.resize(nVar);
  Center.resize(nVar);
  export_name.resize(nVar); // electron density only
  nameStr.resize(nVar);

  string export_name_string = "e_Density";
  nameStr[0] = export_name_string;

  varDim[0] = 1; //scalar
  Center[0] = 1; //point-based
  export_name[0] = nameStr[0].c_str();

  for (long ii = 1; ii < nVar; ++ ii)
  {
    varDim[ii] = 1; //scalar
    Center[ii] = 0; //cell-based

    std::stringstream f_ss;
    f_ss << ii-1;
    std::string f_str(f_ss.str());
    nameStr[ii] = export_name_string + "_HOsol_" + f_str;

    export_name[ii] = nameStr[ii].c_str();
  }

  write_unstructured_mesh_high_order(fileName, binary, nNode, nodeMbr.data(), nElem, typeMbr.data(), elemMbr.data(),
                                     nVar, varDim.data(), Center.data(), export_name.data(), fieldVal.data());
  //flog_GLO<<"\n\nVTK data exported!\n"<<endl;

}

//============================================================

void VtkIO::XMLDensityOutHighOrder(const char* fileName, double physicalTimeIpt,
                                   PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet,
                                   Array1d<long> &tetOut, map<long,long> &nodOut,
                                   long nVar, vector<const char*> &N_Name,  vector<double *> &N_Val,
                                   vector<const char*> &gN_Name, vector<double *> &gNx_Val,
                                   vector<   double *> &gNy_Val, vector<double *> &gNz_Val)
{
  long nNode = nodOut.size();
  long nElem = tetOut.GetRowNum();

  if (flagXMLMbr)
  {
    flagXMLMbr = false;

    timeMbr->SetName("TIME");
    timeMbr->SetNumberOfTuples(1);

    double x, y, z;
    long nIdx;
    map<long,long>::iterator nB,nE,nP;
    nB = nodOut.begin();
    nE = nodOut.end();
    for (nP = nB; nP != nE; ++ nP)
    {
      nIdx = nP->first;
      x = nodeSet->GetX( nIdx );
      y = nodeSet->GetY( nIdx );
      z = nodeSet->GetZ( nIdx );
      nodeXMLMbr->InsertNextPoint( x, y, z );
    }

    for (long eleIdx = 0; eleIdx < nElem; ++ eleIdx)
    {
      Array1d < long >  noTmp;
      noTmp = tetSet->GetNodes(tetOut[eleIdx]);
      tetraMbr->GetPointIds()->SetId(0, nodOut[noTmp[0]]);
      tetraMbr->GetPointIds()->SetId(1, nodOut[noTmp[1]]);
      tetraMbr->GetPointIds()->SetId(2, nodOut[noTmp[2]]);
      tetraMbr->GetPointIds()->SetId(3, nodOut[noTmp[3]]);

      elemXMLMbr->InsertNextCell(tetraMbr);
    }

    unstructuredGridMbr->SetPoints(nodeXMLMbr);
    unstructuredGridMbr->SetCells(VTK_TETRA, elemXMLMbr);
  }
  else
  {
    for (long ii = 1; ii < nVar; ++ ii)
    {
      unstructuredGridMbr->GetCellData()->RemoveArray(ii-1);
    }
  }

  // Density

  vector<vtkSmartPointer<vtkDoubleArray> > density;
  density.resize(nVar);

  density[0] = vtkSmartPointer<vtkDoubleArray>::New();
  density[0]->SetNumberOfComponents(1);
  density[0]->SetName(N_Name[0]);
  for (long jj = 0; jj < nNode; ++ jj) density[0]->InsertNextValue(N_Val[0][jj]);
  unstructuredGridMbr->GetPointData()->SetScalars(density[0]);
  unstructuredGridMbr->GetPointData()->SetActiveScalars(density[0]->GetName());

  for (long ii = 1; ii < nVar; ++ ii)
  {
    density[ii] = vtkSmartPointer<vtkDoubleArray>::New();
    density[ii]->SetNumberOfComponents(1);
    density[ii]->SetName(N_Name[ii]);
    for (long jj = 0; jj < nElem; ++ jj) density[ii]->InsertNextValue(N_Val[ii][jj]);
    unstructuredGridMbr->GetCellData()->AddArray(density[ii]);
  }


  // Gradient of Dentisy

  vector<vtkSmartPointer<vtkDoubleArray> > CharaLen;
  CharaLen.resize(nVar);

  CharaLen[0] = vtkSmartPointer<vtkDoubleArray>::New();
  CharaLen[0]->SetNumberOfComponents(3);
  CharaLen[0]->SetName(gN_Name[0]);
  for (long jj = 0; jj < nNode; ++ jj)
  {
    CharaLen[0]->InsertNextValue(gNx_Val[0][jj]);
    CharaLen[0]->InsertNextValue(gNy_Val[0][jj]);
    CharaLen[0]->InsertNextValue(gNz_Val[0][jj]);
  }
  unstructuredGridMbr->GetPointData()->SetVectors(CharaLen[0]);

  for (long ii = 1; ii < nVar; ++ ii)
  {
    CharaLen[ii] = vtkSmartPointer<vtkDoubleArray>::New();
    CharaLen[ii]->SetNumberOfComponents(3);
    CharaLen[ii]->SetName(gN_Name[ii]);
    for (long jj = 0; jj < nElem; ++ jj)
    {
      CharaLen[ii]->InsertNextValue(gNx_Val[ii][jj]);
      CharaLen[ii]->InsertNextValue(gNy_Val[ii][jj]);
      CharaLen[ii]->InsertNextValue(gNz_Val[ii][jj]);
    }
    unstructuredGridMbr->GetCellData()->AddArray(CharaLen[ii]);
  }


  timeMbr->SetTuple1(0, physicalTimeIpt);
  unstructuredGridMbr->GetFieldData()->AddArray(timeMbr);

  // Write file
  char full_filename[1024];
  if (strstr(fileName, ".vtu") != NULL)
  {
    strcpy(full_filename, fileName);
  }
  else
  {
    sprintf(full_filename, "%s.vtu", fileName);  // add suffix
  }

  XMLWriterMbr->SetFileName(full_filename);
#if VTK_MAJOR_VERSION <= 5
  XMLWriterMbr->SetInput(unstructuredGridMbr);
#else
  XMLWriterMbr->SetInputData(unstructuredGridMbr);
#endif
  XMLWriterMbr->SetDataModeToAppended();
  XMLWriterMbr->SetByteOrderToLittleEndian();
  //XMLWriterMbr->SetCompressorTypeToNone();
  XMLWriterMbr->SetCompressorTypeToZLib();
  //XMLWriterMbr->EncodeAppendedDataOn();
  XMLWriterMbr->EncodeAppendedDataOff();
  XMLWriterMbr->Write();

}

//============================================================

void VtkIO::VTKDensityOutNode(const char* fileName, PointerCount < NodeSet > nodeSet,
                              PointerCount < TetSet > tetSet, float * fieldVal)
{
  long nNode = nodeSet->GetNoNum();
  long nElem = tetSet->numElMbr;

  if (flagMbr)
  {
    flagMbr = false;

    long numnodes;
    numnodes = 3;
    nodeMbr.resize(numnodes*nNode);
    for (long cnt = 0; cnt < nNode; ++ cnt)
    {
      nodeMbr[numnodes*cnt  ] = nodeSet->GetX( cnt );
      nodeMbr[numnodes*cnt+1] = nodeSet->GetY( cnt );
      nodeMbr[numnodes*cnt+2] = nodeSet->GetZ( cnt );
    }

    numnodes = 4;
    elemMbr.resize(numnodes*nElem);
    typeMbr.resize(nElem);
    for (long eleIdx = 0; eleIdx < nElem; ++ eleIdx)
    {
      Array1d < long >  noTmp;
      noTmp = tetSet->GetNodes(eleIdx);
      elemMbr[numnodes*eleIdx  ] = noTmp[0];  // 0-based
      elemMbr[numnodes*eleIdx+1] = noTmp[1];
      elemMbr[numnodes*eleIdx+2] = noTmp[2];
      elemMbr[numnodes*eleIdx+3] = noTmp[3];

      typeMbr[eleIdx] = 10; // Linear Tet; if 24: Quadratic Tet
    }
  }

  // Output to VTK writer
  long binary = 1; // 0:ASCII; 1:BINARY
  long nVar = 1;
  vector<long> varDim;
  varDim.resize(nVar);
  vector<long> Center;
  Center.resize(nVar);
  varDim[0] = 1;
  Center[0] = 1;

  string export_name_string = "e_Density";
  vector< const char* > export_name;
  export_name.resize(1); // electron density only
  export_name[0] = export_name_string.c_str();

  write_unstructured_mesh(fileName, binary, nNode, nodeMbr.data(), nElem, typeMbr.data(), elemMbr.data(),
                          nVar, varDim.data(), Center.data(), export_name.data(), &fieldVal);
  //flog_GLO<<"\n\nVTK data exported!\n"<<endl;

}

//============================================================

void VtkIO::VTKOutPoint(const char* fileName, vector<float> & expGaussP, vector<float> & expGaussN)
{
  string export_name_string = "e_Density";

  vector< const char* > export_name;
  export_name.resize(1); // electron density only
  export_name[0] = export_name_string.c_str();

  long nNode = expGaussN.size();

  // Output to VTK writer
  long binary = 1; // 0:ASCII; 1:BINARY
  long nVar = 1;
  vector<long> varDim;
  varDim.resize(nVar);
  varDim[0] = 1;

  float * export_value = expGaussN.data();

  write_point_mesh(fileName, binary, nNode,
                   expGaussP.data(), nVar, varDim.data(),
                   export_name.data(), &export_value);
  //flog_GLO<<"\n\nVTK data exported!\n"<<endl;

}

//============================================================

#endif

