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
double error(const vector<double>& AV, const vector<double>& AV2, int n) {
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

vector<double> ave;
vector<double> av2;
vector<double> ave_var;
vector<double> av2_var;

vector<double> sum_prog;
vector<double> su2_prog;
vector<double> sum_var_prog;
vector<double> su2_var_prog;

vector<double> err_prog;
vector<double> err_var_prog;

ofstream file_medie("Medie.dat");
ofstream file_var("Varianza.dat");

//Implementazione
for (int i=0; i<N; i++){
   double sum1 = 0;
   double sum_var = 0;

   for (int j=0; j<L; j++){
      double x = rnd.Rannyu();
      sum1 += x;
      sum_var += pow((x-0.5),2); 

   }

   ave.push_back(sum1/L);
   av2.push_back(pow(ave[i], 2));

   ave_var.push_back(sum_var/L);
   av2_var.push_back(pow(ave_var[i],2));
}

for (int i=0; i<N; i++){
   double sum = 0;
   double sum2 = 0;

   double sum_var = 0;
   double sum2_var = 0;

   for (int j=0; j<i+1; j++){
      sum += ave[j];
      sum2 += av2[j];

      sum_var += ave_var[j];
      sum2_var += av2_var[j];
   }
   sum_prog.push_back(sum/(i+1));
   su2_prog.push_back(sum2/(i+1));
   err_prog.push_back(error(sum_prog, su2_prog, i));

   sum_var_prog.push_back(sum_var/(i+1));
   su2_var_prog.push_back(sum2_var/(i+1));
   err_var_prog.push_back(error(sum_var_prog, su2_var_prog, i));
}

if(file_medie.is_open()){
   for(size_t i=0; i<sum_prog.size(); i++){
      file_medie << (i+1) << ' ' << sum_prog[i] << ' ' << err_prog[i] << endl;
   }
   file_medie.close();
   cout << "Dati medie scritti con successo!" << endl;
} else {
   cerr << "Errore nell'apertura del file" << endl;
}

if(file_var.is_open()){
   for(size_t i=0; i<sum_var_prog.size(); i++){
      file_var << (i+1) << ' ' << sum_var_prog[i] << ' ' << err_var_prog[i] << endl;
   }
   file_var.close();
   cout << "Dati varianza scritti con successo!" << endl;
} else {
   cerr << "Errore nell'apertura del file" << endl;
}



/*************************************************************************************/

//Calcolo chi-quadro
int M_chi = 100;
int n_chi = 10000;
vector <int> ni(M_chi,0);
vector <double> chi2;

ofstream file_chi("Chi.dat");


for(int k=0; k<100; k++) {
   double chi = 0.;
   fill(ni.begin(), ni.end(), 0);

   for(int i=0; i<n_chi; i++) {
      double x = rnd.Rannyu();
      int index = int(x*M_chi);
      ni[index]++;

   }

   for (int j=0; j<M_chi; j++){
      double expected = double(n_chi)/M_chi;
      chi += pow(ni[j] - expected, 2)/expected;
   }

chi2.push_back(chi);
}

if(file_chi.is_open()){
   for(size_t i=0; i<100; i++){
      file_chi << i+1 << ' ' << chi2[i] << endl;
   }
   file_chi.close();
   cout << "Dati chi scritti con successo!" << endl;
} else {
   cerr << "Errore nell'apertura del file" << endl;
}


rnd.SaveSeed();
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
