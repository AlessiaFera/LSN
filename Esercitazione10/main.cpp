#include <iostream>
#include <vector>
#include "mpi.h"
#include "individual.h"
#include "population.h"

using namespace std;

int main (int argc, char *argv[]){
  
  int size, rank;
  MPI_Init(&argc, &argv);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  Population POP;
  POP.initialize(rank, size);
  POP.write_loss(0);

  for (int gen = 1; gen <= POP.get_ngen(); gen++) {
   POP.new_generation();
   if (POP.get_nmigr() > 0 && gen % POP.get_nmigr() == 0) POP.migrate();   // Migrazione ogni N_migr generazioni
   POP.write_loss(gen);
  }

  POP.write_best_path();

  double L_best = POP.get_best_loss();        // La loss di _pop(0) del mio continente
  vector<double> best(size);                 

  MPI_Gather(&L_best, 1, MPI_DOUBLE, &best[0], 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);   // Ogni processo manda la best loss al rank 0, che le raccoglie tutte in un array ordinate per rank

  if (rank == 0) {
      int best_idx = 0;

      for(int i=0; i<size; i++) {   // Cerco continente con loss migliore
        if (best[i] < best[best_idx])   best_idx = i;
      }
      cout << "Miglior percorso: continente " << best_idx << "  L = " << best[best_idx] << endl;
  }

  MPI_Finalize();

  return 0;
}