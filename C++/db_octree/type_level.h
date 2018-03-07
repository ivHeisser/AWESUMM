/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_TYPE_LEVEL_H
#define DATABASE_TYPE_LEVEL_H

#include <vector>
#include <iostream>

#include "global_variables.h"

namespace wlt_db {

class Node;


/*-----------------------------------------------------------------------------------------*/
/*  Type-level link system:                                                                */
/*   nodes are organized into link-lists                                                   */
/*   according to their wavelet types and levels                                           */
/*-----------------------------------------------------------------------------------------*/
class Type_level
{
 private:
  const Global_variables* const g;
  int pow3,                                     // FACETYPE_NUM                      (3^dim)
    pow4,                                       // FACETYPE_NUM * TYPES_NUM          (3^dim * 2^dim)
    pow5;                                       // FACETYPE_NUM * TYPES_NUM * J_MAX
 public:
  std::vector <Node*> tlp_begin;                     // first elements of type-level list
  std::vector <Node*> tlp_end;                       // current last element of the list
  std::vector <int> tlp_number_of_elements;          // number of elements in the list
  
  Type_level (const Global_variables* const);

  void tlp_node_include_f (Node*);          // include node into tlp list (front)
  void tlp_node_include_b (Node*);          // include node into tlp list (back)
  void tlp_node_exclude (Node*);            // exclude node from tlp list
  

  inline int tlp_index                      // 1D index <--> (face_type,type,level)
    (const int& face_type, const int& type, const int& level, const int& proc)
    {
#ifdef EBUG_SAFE
      if ( (level<1) || (level > g->J_MAX) || (type<0) || (type>=g->TYPES_NUM) ||
          (proc<0) || (proc>=g->par_size) || (face_type<0) || (face_type>=pow3) ) {
        std::cout << "  DEBUG: error in Type_level::tlp_index( "
          << "type (EXPECT[0," << g->TYPES_NUM << "])=" << type 
          << ", level (EXPECT [1," << g->J_MAX << "])=" << level 
          << ", face_type (EXPECT [0," << pow3 - 1 << "])=" << face_type
          << ", proc (EXPECT [0," << g->par_size - 1 << "] ) =" << proc << " )"
          << std::endl << "  wrong parameter value" << std::endl;
          // BACKTRACE stuff
          void *array[10];
          size_t size;
          size = backtrace(array, 10);// get void*'s for all entries on the stack
          backtrace_symbols_fd(array, size, STDERR_FILENO);

        exit(1);
      }
      test_index( face_type + type*pow3 + (level-1)*pow4 + proc*pow5, "tlp_index()" );
#endif
      return face_type + type*pow3 + (level-1) * pow4 + proc*pow5;
    }

  inline int get_pow3 () const {return pow3;}
  inline int get_pow5 () const {return pow5;}
  
  inline void decr_tlp_number_of_elements(int i) {
#ifdef EBUG_SAFE
    test_index( i, "decr_tlp_number_of_elements()" );
#endif
    tlp_number_of_elements[i] --;
  }
  inline void incr_tlp_number_of_elements(int i) {
#ifdef EBUG_SAFE
    test_index( i, "incr_tlp_number_of_elements()" );
#endif
    tlp_number_of_elements[i] ++;
  }
  inline int get_tlp_number_of_elements(int i) {
#ifdef EBUG_SAFE
    test_index( i, "get_tlp_number_of_elements()" );
#endif
    return tlp_number_of_elements[i];
  }
  
#ifdef EBUG_SAFE
 private:
  inline void test_index(int i, char* str) {
    if (i>=tlp_number_of_elements.size() || i<0) {
      printf ("%s: wrong index %d for size %d",str,i,tlp_number_of_elements.size());
      exit(1);
    }
  }
#endif
};



} // namespace wlt_db


#endif /* DATABASE_TYPE_LEVEL_H */
