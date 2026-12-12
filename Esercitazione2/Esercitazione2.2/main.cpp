#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>

using namespace std;


double error(double ave, double ave2, int n) {
    if (n==0) {
       return 0;
    } else {
       return sqrt((ave2 - pow(ave,2))/n);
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


int  M = 10000;      // Random walk totali
int N = 100;         // blocchi
int L = M/N;         // Random walk per blocco
int nstep = 100;     // Passi di ogni random walk
int a = 1.;

vector<double> sum_lat(nstep + 1, 0.), sum2_lat(nstep + 1, 0.);
vector<double> sum_cont(nstep + 1, 0.), sum2_cont(nstep + 1, 0.);


for(int i=0; i<N; i++) {
   vector<double> r2_lat(nstep + 1, 0.), r2_cont(nstep + 1, 0.);

   for (int j=0; j<L; j++){
      double pos_lat[3]  = {0., 0., 0.};
      double pos_cont[3] = {0., 0., 0.};

      for(int s=1; s<=nstep; s++){
         // Reticolo cubico
         int asse = int(3*rnd.Rannyu());
         if(rnd.Rannyu()<0.5)    pos_lat[asse] += a;
         else                    pos_lat[asse] -= a;

         // Continuo
         double theta = acos(1. - 2. * rnd.Rannyu());
         double phi   = 2. * M_PI * rnd.Rannyu();
         pos_cont[0] += a * sin(theta) * cos(phi);
         pos_cont[1] += a * sin(theta) * sin(phi);
         pos_cont[2] += a * cos(theta);

         r2_lat[s]  += pos_lat[0]*pos_lat[0] + pos_lat[1]*pos_lat[1] + pos_lat[2]*pos_lat[2];
         r2_cont[s] += pos_cont[0]*pos_cont[0] + pos_cont[1]*pos_cont[1] + pos_cont[2]*pos_cont[2];
      }
   }
      // radice della media nel blocco, per ogni passo
   for (int s = 0; s <= nstep; s++) {
      double b_lat  = sqrt(r2_lat[s] / L);
      double b_cont = sqrt(r2_cont[s] / L);
      sum_lat[s]  += b_lat;   sum2_lat[s]  += b_lat * b_lat;
      sum_cont[s] += b_cont;  sum2_cont[s] += b_cont * b_cont;
   }
}

ofstream file_rw("RW.dat");
ofstream file_rw_cont("RW_cont.dat");

for (int s = 0; s <= nstep; s++) {
   double m  = sum_lat[s] / N,  m2  = sum2_lat[s] / N;
   double mc = sum_cont[s] / N, mc2 = sum2_cont[s] / N;
   double err  = error(m, m2, N-1);
   double errc = error(mc, mc2, N-1);

   file_rw      << s << ' ' << m  << ' ' << err  << endl;
   file_rw_cont << s << ' ' << mc << ' ' << errc << endl;
}

file_rw.close();
file_rw_cont.close();
cout << "Dati random walk scritti con successo!" << endl;

   rnd.SaveSeed();
   return 0;
}