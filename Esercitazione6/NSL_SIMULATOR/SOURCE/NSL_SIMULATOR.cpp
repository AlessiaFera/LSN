/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

#include <iostream>
#include "system.h"

using namespace std;

int main (int argc, char *argv[]){

  int nconf = 1;
  bool scan = true;              // false = TEST (una sola T, quella di input.dat, senza equilibrazione)
                                  // true  = SCANSIONE in temperatura
  int n_eq = 20000;                   // passi di equilibrazione 
  System SYS;                     // Definisce un oggetto di tipo sistema
  SYS.initialize();               // Lo inizializza
  SYS.initialize_properties();    // Ne inizializza le proprietà
  SYS.block_reset(0);             // Azzera i contatori di misura

//Equilibrazione
if(!scan){                                    
    SYS.block_reset(0);
    for(int i=0; i < SYS.get_nbl(); i++){
      for(int j=0; j < SYS.get_nsteps(); j++){
        SYS.step();
        SYS.measure();
      }
      SYS.averages(i+1);
      SYS.block_reset(i+1);
    }
  }
  else {                                        // Scansione
    double T_max = 2.0, dT = 0.1;
    int    nT    = 16;                          // 2.0, 1.9, ..., 0.5
    for(int t=0; t < nT; t++){
      SYS.set_temp(T_max - t*dT);               // nuova temperatura
      SYS.reset_averages();                     // medie pulite

      for(int k=0; k < n_eq; k++) SYS.step();   // equilibrazione, senza misure
      SYS.block_reset(0);

      for(int i=0; i < SYS.get_nbl(); i++){     // produzione: i blocchi si aggiungono in coda ai file
        for(int j=0; j < SYS.get_nsteps(); j++){
          SYS.step();
          SYS.measure();
        }
        SYS.averages(i+1);
        SYS.block_reset(i+1);
      }
      cout << "T = " << T_max - t*dT << " completata" << endl;
    }
  }

  SYS.finalize();
  return 0;
}

/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/
