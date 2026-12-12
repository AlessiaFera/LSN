#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>
#include <algorithm>

using namespace std;

double error(const vector<double>& AV, const vector<double>& AV2, int n) {
   if (n==0) {
      return 0;
   } else {
      return sqrt((AV2[n] - pow(AV[n],2))/n);
   }
}

double S(double T, double S0, double r, double sigma, double Z) {
   return S0 * exp((r - pow(sigma, 2.)/2.) * T + sigma * Z * sqrt(T));
}

double Call(double r, double T, double S, double K) {
   return exp(- r * T) * max(0., S-K);
}

double Put(double r, double T, double S, double K) {
   return exp(- r * T) * max(0., K-S);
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

   double S0 = 100.;
   double K = 100.;
   double T = 1.;
   double r = 0.1;
   double sigma = 0.25;
   double ST = 0;

   int  M = 10000;
   int N = 100;
   int L = M/N;
   int nsteps = 100;

   double dt = T/nsteps;

   //variabili caso diretto
   vector<double> aveC;
   vector<double> av2C;
   vector<double> sum_progC;
   vector<double> su2_progC;
   vector<double> err_progC;

   vector<double> aveP;
   vector<double> av2P;
   vector<double> sum_progP;
   vector<double> su2_progP;
   vector<double> err_progP;

   ofstream file_call("Call.dat");
   ofstream file_put("Put.dat");

   //variabili caso discreto
   vector<double> aveC_i;
   vector<double> av2C_i;
   vector<double> sum_progC_i;
   vector<double> su2_progC_i;
   vector<double> err_progC_i;

   vector<double> aveP_i;
   vector<double> av2P_i;
   vector<double> sum_progP_i;
   vector<double> su2_progP_i;
   vector<double> err_progP_i;

   ofstream file_call_i("Call_discr.dat");
   ofstream file_put_i("Put_discr.dat");


   for (int i=0; i<N; i++){
      double C = 0;
      double P = 0;

      for (int j=0; j<L; j++){
         double Z = rnd.Gauss(0, 1);
         ST = S(T, S0, r, sigma, Z);
         C += Call(r, T, ST, K);
         P += Put(r, T, ST, K);
      }
      aveC.push_back(C/L);
      av2C.push_back(pow(aveC[i], 2));

      aveP.push_back(P/L);
      av2P.push_back(pow(aveP[i], 2));
   }

   for (int i=0; i<N; i++){
      double sumC = 0;
      double sum2C = 0;

      double sumP = 0;
      double sum2P = 0;

      for (int j=0; j<i+1; j++){
         sumC += aveC[j];
         sum2C += av2C[j];

         sumP += aveP[j];
         sum2P += av2P[j];
      }

      sum_progC.push_back(sumC/(i+1));
      su2_progC.push_back(sum2C/(i+1));
      err_progC.push_back(error(sum_progC, su2_progC, i));

      sum_progP.push_back(sumP/(i+1));
      su2_progP.push_back(sum2P/(i+1));
      err_progP.push_back(error(sum_progP, su2_progP, i));
   }

   //calcolo discretizzazione
   for (int i=0; i<N; i++){
      double C = 0;
      double P = 0;

      for (int j=0; j<L; j++){
         double STi = S0;
         
         for (int m=0; m<nsteps; m++) {
         double Z = rnd.Gauss(0, 1);
         STi = S(dt, STi, r, sigma, Z);
         }
         C += Call(r, T, STi, K);
         P += Put(r, T, STi, K);
      }
      aveC_i.push_back(C/L);
      av2C_i.push_back(pow(aveC_i[i], 2));


      aveP_i.push_back(P/L);
      av2P_i.push_back(pow(aveP_i[i], 2));
   }

   for (int i=0; i<N; i++){
      double sumC = 0;
      double sum2C = 0;

      double sumP = 0;
      double sum2P = 0;

      for (int j=0; j<i+1; j++){
         sumC += aveC_i[j];
         sum2C += av2C_i[j];

         sumP += aveP_i[j];
         sum2P += av2P_i[j];
      }

      sum_progC_i.push_back(sumC/(i+1));
      su2_progC_i.push_back(sum2C/(i+1));
      err_progC_i.push_back(error(sum_progC_i, su2_progC_i, i));

      sum_progP_i.push_back(sumP/(i+1));
      su2_progP_i.push_back(sum2P/(i+1));
      err_progP_i.push_back(error(sum_progP_i, su2_progP_i, i));
   }

   if(file_call.is_open()){
      for(size_t i=0; i<sum_progC.size(); i++){
         file_call << (i+1) << ' ' << sum_progC[i] << ' ' << err_progC[i] << endl;
      }
      file_call.close();
      cout << "Dati call scritti con successo!" << endl;
   } else {
      cerr << "Errore nell'apertura del file call" << endl;
   } 

   if(file_put.is_open()){
      for(size_t i=0; i<sum_progP.size(); i++){
         file_put << (i+1) << ' ' << sum_progP[i] << ' ' << err_progP[i] << endl;
      }
      file_put.close();
      cout << "Dati put scritti con successo!" << endl;
   } else {
      cerr << "Errore nell'apertura del file put" << endl;
   }

   if(file_call_i.is_open()){
      for(size_t i=0; i<sum_progC_i.size(); i++){
         file_call_i << (i+1) << ' ' << sum_progC_i[i] << ' ' << err_progC_i[i] << endl;
      }
      file_call_i.close();
      cout << "Dati call discretizzati scritti con successo!" << endl;
   } else {
      cerr << "Errore nell'apertura del file call" << endl;
   } 

   if(file_put_i.is_open()){
      for(size_t i=0; i<sum_progP_i.size(); i++){
         file_put_i << (i+1) << ' ' << sum_progP_i[i] << ' ' << err_progP_i[i] << endl;
      }
      file_put_i.close();
      cout << "Dati put discretizzati scritti con successo!" << endl;
   } else {
      cerr << "Errore nell'apertura del file put" << endl;
   }

   rnd.SaveSeed();
   return 0;
}