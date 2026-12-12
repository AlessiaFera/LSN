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
int N = 100;
int L = M/N;

vector<double> ave;
vector<double> av2;

vector<double> ave_cum;
vector<double> av2_cum;

vector<double> sum_prog;
vector<double> su2_prog;

vector<double> sum_prog_cum;
vector<double> su2_prog_cum;

vector<double> err_prog;

vector<double> err_prog_cum;

ofstream file_int("Integrale.dat");
ofstream file_impsamp("Integrale_IS.dat");
ofstream file_cumul("Cumul.dat");

for (int i=0; i<N; i++){
    double sum1 = 0;
    double sum1_cum = 0;

    for (int j=0; j<L; j++){
        double x = rnd.Cumul();
        sum1 += (M_PI / 2) * cos((M_PI * rnd.Rannyu()) / 2);
        sum1_cum += ((M_PI / 2) * cos((M_PI * x) / 2))/(2 - 2 * x);
    }
    ave.push_back(sum1/L);
    av2.push_back(pow(ave[i], 2));

    ave_cum.push_back(sum1_cum/L);
    av2_cum.push_back(pow(ave_cum[i], 2));
}

for (int i=0; i<N; i++){
    double sum = 0;
    double sum2 = 0;

    double sum_cum = 0;
    double sum2_cum = 0;

    for (int j=0; j<i+1; j++){
       sum += ave[j];
       sum2 += av2[j];

       sum_cum += ave_cum[j];
       sum2_cum += av2_cum[j];
    }
    sum_prog.push_back(sum/(i+1));
    su2_prog.push_back(sum2/(i+1));
    err_prog.push_back(error(sum_prog, su2_prog, i));

    sum_prog_cum.push_back(sum_cum/(i+1));
    su2_prog_cum.push_back(sum2_cum/(i+1));
    err_prog_cum.push_back(error(sum_prog_cum, su2_prog_cum, i));
}

if(file_int.is_open()){
    for(size_t i=0; i<sum_prog.size(); i++){
       file_int << i+1 << ' ' << sum_prog[i] << ' ' << err_prog[i] << endl;
    }
    file_int.close();
    cout << "Dati integrali scritti con successo!" << endl;
 } else {
    cerr << "Errore nell'apertura del file" << endl;
 }

 if(file_impsamp.is_open()){
    for(size_t i=0; i<sum_prog_cum.size(); i++){
       file_impsamp << i+1 << ' ' << sum_prog_cum[i] << ' ' << err_prog_cum[i] << endl;
    }
    file_impsamp.close();
    cout << "Dati integrali con metodo importance sampling scritti con successo!" << endl;
 } else {
    cerr << "Errore nell'apertura del file" << endl;
 }


 if(file_cumul.is_open()){
    for(int i=0; i<M; i++){
       file_cumul << rnd.Cumul() << endl;
    }
    file_cumul.close();
    cout << "Dati cumulativi scritti con successo!" << endl;
 } else {
    cerr << "Errore nell'apertura del file" << endl;
 }

   rnd.SaveSeed();
   return 0;
}