
#include <vtkVersion.h>
#include <vtkSmartPointer.h>
#include <vtkFloatArray.h>
#include <vtkDoubleArray.h>
#include <vtkPoints.h>
#include <vtkTetra.h>
#include <vtkQuadraticTriangle.h>
#include <vtkCellArray.h>
#include <vtkPointData.h>
#include <vtkCellData.h>
#include <vtkUnstructuredGrid.h>
#include <vtkXMLUnstructuredGridWriter.h>
#include <vtkDataCompressor.h>
#include "mesh.h"

#ifndef VTKIOH
#define VTKIOH


class VtkIO
{
private:

  bool               flagMbr;
  std::vector<float> nodeMbr;
  std::vector<long>   elemMbr;
  std::vector<long>   typeMbr;

  bool                                          flagXMLMbr;
  vtkSmartPointer<vtkDoubleArray>               eigMbr;
  vtkSmartPointer<vtkPoints>                    nodeXMLMbr;
  vtkSmartPointer<vtkQuadraticTriangle>         faceXMLMbr;
  vtkSmartPointer<vtkCellArray>                 elemXMLMbr;

  vtkSmartPointer<vtkUnstructuredGrid>          unstructuredGridMbr;
  vtkSmartPointer<vtkXMLUnstructuredGridWriter> XMLWriterMbr;

  /*
  // For temperature
  bool               flagTempMbr;
  std::vector<float> nodeTempMbr;
  std::vector<long>   elemTempMbr;
  std::vector<long>   typeTempMbr;
  */

public:

  VtkIO();

  /*
  void VTKOutCell(const char* fileName,
                  PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet, Array1d<long>  &tetraIpt,
                  const char * const * varnames, float ** fieldVal);

  void VTKTemperatureOutNode(const char* fileName,
                             PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet,
                             map<long,long> &nodesIpt, Array1d<long>  &tetraIpt,
                             const char * const * varnames, float ** fieldVal);

  void VTKErmsNode(const char* fileName, double physicalTimeIpt,
                   PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet,
                   map<long,long> &nodesIpt, Array1d<long>  &tetraIpt,
                   float * fieldVal);

  void VTKDensityOutHighOrder(const char* fileName, PointerCount < NodeSet > nodeSet,
                              PointerCount < TetSet > tetSet, long nVar, vector<float *> &fieldVal);

  void XMLDensityOutHighOrder(const char* fileName, double physicalTimeIpt,
                              PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet,
                              Array1d<long> &tetOut, map<long,long> &nodOut,
                              long nVar, vector<const char*> &N_Name,  vector<double *> &N_Val,
                              vector<const char*> &gN_Name, vector<double *> &gNx_Val,
                              vector<   double *> &gNy_Val, vector<double *> &gNz_Val);

  void VTKDensityOutNode(const char* fileName, PointerCount < NodeSet > nodeSet,
                         PointerCount < TetSet > tetSet, float * fieldVal);

  void VTKOutPoint(const char* fileName, vector<float> & expGaussP, vector<float> & expGaussN);
  */

  void VTKOutNode(const char* fileName, std::vector<node>& nodeIpt, std::vector<face>& faceIpt,
                  const char * const * varnames, float ** fieldVal, long numExport);

  void XMLDensityOutHighOrder(bool flag, const char* fileName, double eigenValue, node* nodeIpt, long nNode, face* faceIpt, long nFace,
                              const char * const * varnames, float ** fieldVal, long numExport);

  //void VTKOutNode(const char* fileName,
  //                PointerCount < NodeSet > nodeSet, PointerCount < TetSet > tetSet,
  //                map<long,long> &nodesIpt, map<long,long> &edgesIpt, Array1d<Vector3d> &edgeCenterIpt,
  //                Array1d<long>  &tetraIpt, const char * const * varnames, float ** fieldVal);

};

#endif

