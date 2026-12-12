#ifndef __City__
#define __City__

#include <armadillo>

using namespace std;
using namespace arma;

class City {

private:
  const int _ndim = 2; // Dimensionality of the system
  vec _x;               // Current position vector

public: // Function declarations
  void initialize() {               // Initialize city: set size of _x and set position to zero
    _x.zeros(_ndim);
  }                             
  double getposition(int dim){      // Get the position along dimension dim
    return _x(dim);
  }                   
  void   setposition(int dim, double position){        // Set the position along dimension dim
    _x(dim) = position;
  }  
};

#endif // __City__