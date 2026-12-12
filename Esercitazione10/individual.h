/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/

#ifndef __individual__
#define __individual__

#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <armadillo>
#include <stdlib.h> //exit

using namespace std;
using namespace arma;

class Individual {
private:
    int _ndim;      // Numero di città
    uvec _path;     // Cromosoma: indici delle città
    double _loss;   // Lunghezza del percorso

public:
    void initialize(int ndim);            // Pone N città e il percorso ordinato [0,1,...,N-1]
    bool check();                        // Controlla che l'individuo rispetti i vincoli
    void setloss(double loss);          // Pone il valore della loss
    double getloss();                   // Restituisce il valore della loss
    int  getcity(int i);                 // Restituisce la città nella posizione i
    void setcity(int i, int city);       // Pone la città nella posizione i
    int  getndim();                      // Restituisce il numero di città
    void print();                        // Stampa il percorso a schermo

    // Mutazioni
    void permutazione(int i, int j);                // Scambia le città nelle posizioni i e j
    void shift(int start, int m, int n);            // Sposta m città contigue di n posizioni
    void shift_perm(int start1, int start2, int m); // Scambia due blocchi differenti di m città
    void inversion(int start, int m);               // Inverte m città contigue

};
 

#endif // __individual__

/****************************************************************
*****************************************************************
    _/    _/  _/_/_/  _/       Numerical Simulation Laboratory
   _/_/  _/ _/       _/       Physics Department
  _/  _/_/    _/    _/       Universita' degli Studi di Milano
 _/    _/       _/ _/       Prof. D.E. Galli
_/    _/  _/_/_/  _/_/_/_/ email: Davide.Galli@unimi.it
*****************************************************************
*****************************************************************/
