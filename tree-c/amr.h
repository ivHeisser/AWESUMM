/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_AMR_H
#define DATABASE_AMR_H

#include <string>
#include <iterator>
#include "tree.h"

/* -------------------------------------------------------------------------- */
/*   Files "amr.h" and "amr.cc" are not dimension independent.                */
/*   Different space dimension produce different output:                      */
/*   1         - file in XMGR ASCI format                                     */
/*   2 or 3    - file in VTK or PLOT3D ASCI or binary formats                 */
/*   any other - no output file                                               */
/* -------------------------------------------------------------------------- */
#define SPACEDIM 3

/* -------------------------------------------------------------------------- */
/*   Please define "SIMPLE_AMR" in order to ignore incomplete cells           */
/*   during AMR output. In this case it is not necessary to call              */
/*   DB_make_amr before printing the output files with                        */
/*   DB_amr_vtk_write or DB_amr_plot3d_write subroutines                      */
/* -------------------------------------------------------------------------- */
#define SIMPLE_AMR

/* -------------------------------------------------------------------------- */
/*   Please define the following makros for some tree related statistics.     */
/*   If you are planning to generate output files in VTK or PLOT3D formats,   */
/*   you might not need them.                                                 */
/* -------------------------------------------------------------------------- */
//#define WRITE_AMRTREE_FILE
//#define AMRTREE_FILE_NAME1 "tll_info"
//#define AMRTREE_FILE_NAME2 "tll_cell"

/***********************************************************/
#if (SPACEDIM == 3 || SPACEDIM == 2)    /*  2 or 3-D case  */
/***********************************************************/
/*
  Data will be written in VTK binary or ASCI
  unstructured mesh format (*.vtk) to be
  used with ParaView, VisIt or similar software.
*/
#define MAKE_TETRAHEDRA 1
/* -------------------------------------------------------------------------- */
/*   define MAKE_TETRAHEDRA 1 to produce 6 VTK_TETRA for each AMR cell        */
/*   define MAKE_TETRAHEDRA 0 to produce 1 VTK_VOXEL for each AMR cell        */
/* -------------------------------------------------------------------------- */
#define RANDYSNUMBER 0          // Randy's magic number for PLOT3D files

#include <vector>
#include <list>


class Box {                      // VTK cell
 public:
#if (SPACEDIM == 2)
  Node* p[4];                    // has 4 corners
  Box (Node* p_[4]) {
    p[0] = p_[0]; p[1] = p_[1]; p[2] = p_[2]; p[3] = p_[3];
  }
  Box (Node* p0, Node* p1, Node* p2, Node* p3) {
    p[0]=p0; p[1]=p1; p[2]=p2; p[3]=p3;
  }
#else
  Node* p[8];                    // has 8 corners
  Box (Node* p_[8]) {
    for (int i=0; i<8; ++i) p[i] = p_[i];
  }
  Box (Node* p0, Node* p1, Node* p2, Node* p3,
       Node* p4, Node* p5, Node* p6, Node* p7) {
    p[0]=p0; p[1]=p1; p[2]=p2; p[3]=p3;
    p[4]=p4; p[5]=p5; p[6]=p6; p[7]=p7;
  }
#endif
  ~Box () {}
};


class AMR {
 public:
  AMR (Forest*, const Global_variables*);
  void write_amr (const char*, const char*);
  void write_amr_plot3d (const char*, const char*);
  void set_string_header (const char*);
 private:
  static const int SN_MAX = 4;              // max number of variables is 10^SN_MAX-1
  bool IS_BIG_ENDIAN;
  Forest *f;
  const Global_variables *g;

  std::string string_header;
  std::vector <std::string> data_names;

  int size;                                  // total number of points
  int cells;                                 // total number of cells
  std::list <Box> final_box_list;
  std::list <Box> box_list;
  std::list <Box> next_box_list;
  std::list <Box>::iterator it;

  void set_points (FILE*, const bool,       // write points and set their vID's
		   const int val_index=-1);
  void set_cells (FILE*, const bool, const int format=0);        // write cells
  inline void vtk_print_point (Node*, FILE*, const bool);
  void create_box_tree ();
  void set_point_data (FILE*, const bool);                       // write point data
  void set_point_data_names ();
  void vtk_print_point_data (Node*, FILE*, const bool, const int);
  inline float FloatSwap( float );

  void set_points_plot3d (const int,float*xyz=0,float*var=0);
  bool test_presence_and_significance (Node* n[], int length);
};



/***********************************************************/
#elif (SPACEDIM == 1)                        /*  1-D case  */
/***********************************************************/
/*
  Data will be sorted by the coordinate
  and printed in text format (*.dat)
  to be used with XMGR or similar software
*/
#include <vector>
class Record {
 public:
  int x;                                               // coordinate
  Node * node;                                         // pointer to the node
  Record () {}
  Record (const int x_, Node *n_) : x(x_), node(n_) {}
  inline bool operator< (const Record &r) const {
    return (x < r.x); }
};

class AMR {
 public:
  AMR (Forest*, const Global_variables*);
  void write_amr (const char*, const char*);
  void write_amr_plot3d (const char*, const char*);
  void set_string_header (const char*);
 private:
  Forest *f;
  const Global_variables *g;
  vector <Record> rec;
  std::vector <Record>::iterator it;
  std::string string_header;
  int size;                                        // total number of nodes
  void fill_record_vector ();
  bool test_presence_and_significance (Node* n[], int length);
};


/***********************************************************/
#else
/***********************************************************/
/*
  No data will be written into file
*/
class AMR {
 public:
  AMR (Forest*, const Global_variables*) {}
  void write_amr (const char*, const char*) {}
  void write_amr_plot3d (const char*, const char*) {}
  void set_string_header (const char*);
 private:
  static const int SN_MAX = 4;
  Forest *f;
  const Global_variables *g;
  std::string string_header;
  std::vector <std::string> data_names;
  int size;
  int cells;
};


/***********************************************************/
#endif
/***********************************************************/

#endif /* DATABASE_AMR_H */
