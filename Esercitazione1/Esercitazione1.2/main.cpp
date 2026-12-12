#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>

using namespace std;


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

int  M = 10000;
vector <int> N = {1, 2, 10, 100};


vector<double> sum_st;
vector<double> sum_exp;
vector<double> sum_lor;



for (size_t k = 0; k < N.size(); k++) {
   sum_st.clear();
   sum_exp.clear();
   sum_lor.clear();

   ofstream file_st("SN_standard_" + to_string(N[k]) + ".dat");
   ofstream file_exp("SN_esponenziale_" + to_string(N[k]) + ".dat");
   ofstream file_lor("SN_Lorentz_" + to_string(N[k]) + ".dat");

   for(int i=0; i<M; i++) {
      double sum1_st = 0;
      double sum1_exp = 0;
      double sum1_lor = 0;
      
      for (int j=0; j<N[k]; j++){
         double x_st = rnd.Rannyu();
         sum1_st += x_st;

         double x_exp = rnd.Exp(1.);
         sum1_exp += x_exp;

         double x_lor = rnd.Lorentziana(0., 1.);
         sum1_lor += x_lor;

      }
   sum_st.push_back(sum1_st/N[k]);
   sum_exp.push_back(sum1_exp/N[k]);
   sum_lor.push_back(sum1_lor/N[k]);
   }


if(file_st.is_open()){
    for(size_t i=0; i<sum_st.size(); i++){
       file_st << sum_st[i] << endl;
    }
    file_st.close();
    cout << "Dati integrali scritti con successo!" << endl;
 } else {
    cerr << "Errore nell'apertura del file" << endl;
 }

if(file_exp.is_open()){
    for(size_t i=0; i<sum_exp.size(); i++){
       file_exp << sum_exp[i] << endl;
    }
    file_exp.close();
    cout << "Dati integrali scritti con successo!" << endl;
 } else {
    cerr << "Errore nell'apertura del file" << endl;
 }

if(file_lor.is_open()){
    for(size_t i=0; i<sum_lor.size(); i++){
       file_lor << sum_lor[i] << endl;
    }
    file_lor.close();
    cout << "Dati integrali scritti con successo!" << endl;
 } else {
    cerr << "Errore nell'apertura del file" << endl;
 }
}



   rnd.SaveSeed();
   return 0;
}