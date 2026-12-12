#include <iostream>
#include "individual.h"
#include "population.h"

using namespace std;

int main (int argc, char *argv[]){

  Population POP;
  POP.initialize();
  POP.write_loss(0);

  for (int gen = 1; gen <= POP.get_ngen(); gen++) {
   POP.new_generation();
   POP.write_loss(gen);
  }

  POP.write_best_path();



return 0;
}