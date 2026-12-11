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
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>

using namespace std;

//Definition of error function
double error(vector<double> AV, vector<double> AV2, int n) {
   if (n==0) {
      return 0;
   } else {
      return sqrt((AV2[n] - pow(AV[n],2))/n);
   }
}

int main (int argc, char *argv[]){

   Random rnd;
   int seed[4];
   int p1, p2;
   ifstream Primes("Primes");
   if (Primes.is_open()){
      Primes >> p1 >> p2 ;
   } else cerr << "PROBLEM: Unable to open Primes" << endl;
   Primes.close();

   ifstream input("seed.in");
   string property;
   if (input.is_open()){
      while ( !input.eof() ){
         input >> property;
         if( property == "RANDOMSEED" ){
            input >> seed[0] >> seed[1] >> seed[2] >> seed[3];
            rnd.SetRandom(seed,p1,p2);
         }
      }
      input.close();
   } else cerr << "PROBLEM: Unable to open seed.in" << endl;

   //Definition of variables
int  M = 10000;
int N = 100;
int L = M/N;
double d = 1.;
double l = 0.8;

vector<double> ave;
vector<double> av2;

vector<double> sum_prog;
vector<double> su2_prog;

vector<double> err_prog;

ofstream file_pi("pi.dat");

//Implementazione
for (int i=0; i<N; i++){
   int N_hit = 0;

   for (int j=0; j<L; j++){
      double x = rnd.Rannyu(0, d);
      double x1, y1, theta;

    do {
        x1 = rnd.Rannyu(-1, 1);
        y1 = rnd.Rannyu(-1, 1);
    } while (x1*x1 + y1*y1 >= 1.0);

    theta = acos(x1 / sqrt(x1*x1 + y1*y1));

    if ( (l/2) * sin(theta) >= x || (l/2) * sin(theta) >= d - x ) {
        N_hit++;
    }
   }

   double stima_pi = 2*l*L/(N_hit*d);
   ave.push_back(stima_pi);
   av2.push_back(pow(ave[i], 2));

}

for (int i=0; i<N; i++){
   double sum = 0;
   double sum2 = 0;
      for (int j=0; j<i+1; j++){
      sum += ave[j];
      sum2 += av2[j];
      }

    sum_prog.push_back(sum/(i+1));
    su2_prog.push_back(sum2/(i+1));
    err_prog.push_back(error(sum_prog, su2_prog, i));
}

if(file_pi.is_open()){
   for(size_t i=0; i<sum_prog.size(); i++){
      file_pi << i+1 << ' ' << sum_prog[i] << ' ' << err_prog[i] << endl;
   }
   file_pi.close();
   cout << "Dati medie scritti con successo!" << endl;
} else {
   cerr << "Errore nell'apertura del file" << endl;
}

rnd.SaveSeed();
return 0;
}