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
  System SYS;                     // Definisce un oggetto di tipo sistema
  SYS.initialize();               // Lo inizializza
  SYS.initialize_properties();    // Ne inizializza le proprietà
  SYS.block_reset(0);             // Azzera i contatori di misura

  for(int i=0; i < SYS.get_nbl(); i++){ //ciclo esterno sul numero dei blocchi
    for(int j=0; j < SYS.get_nsteps(); j++){ //ciclo interno sul numero di step per blocco, 
      SYS.step();     //in cui fa un passo che evolve microscopicamente la configurazione delle particelle
      SYS.measure();  // misura le proprietà della configurazione raggiunta
//      if(j%50 == 0){
//       SYS.write_XYZ(nconf); //Write actual configuration in XYZ format //Commented to avoid "filesystem full"! 
//       nconf++;
//      }
    }
    SYS.averages(i+1); // si calcolano le medie finito il blocco
    SYS.block_reset(i+1); // si azzerano i contatori delle quantità misurate
  }
  SYS.finalize(); // si scrivono le configurazioni finali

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
