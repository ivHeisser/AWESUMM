/*!---------------------------------------------------------------*/
/*     Separate Data for a Database                               */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_DATA_H
#define DATABASE_DATA_H

#include <boost/archive/text_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <iostream>
#include <sstream>

#include <cstddef>


/// Common IDs, types, and constants for all the databases
#include "../common_IDs.h"




// Fixed size data, perhaps to be stored outside of the node
template <std::size_t ii_s, std::size_t val_s, std::size_t ival_s>
  class Data
{
 private:
  
  // coordinates
  std::array<int,ii_s> ii {};
  
  // function values
  std::array<Value,val_s> val {};
  
  // integer function values
  std::array<int,ival_s> ival {};
  
  // I/O etc.
  friend class boost::serialization::access;
  template <typename Archive>
    void serialize(Archive &ar, const unsigned int version) {
    ar & ii & val & ival; }
  
 public:
  bool operator == (const Data& d) const {
    return d.ii == ii && d.val == val && d.ival == ival;
  }
  
  Data & operator = (const Data& d_) {
    ii = d_.ii;
    val = d_.val;
    ival = d_.ival;
    return *this;
  }
  
  void set_ii (const int* ii_) {
    for (size_t i=0; i<ii_s; ++i)
      ii[i] = ii_[i];
  }
  void set_val (const Value* val_) {
    for (size_t i=0; i<val_s; ++i)
      val[i] = val_[i];
  }
  void set_ival (const int* ival_) {
    for (size_t i=0; i<ival_s; ++i)
      ival[i] = ival_[i];
  }
  std::array<int,ii_s>&    get_ii () { return ii; }
  std::array<Value,val_s>& get_val () { return val; }
  std::array<int,ival_s>&  get_ival () { return ival; }
};


#endif /* DATABASE_DATA_H */
