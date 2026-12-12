#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>
#include <algorithm>
#include <stdexcept>

using namespace std;

double psi_T(double x, double mu, double sigma) {
   return exp(-(x-mu)*(x-mu)/(2.*sigma*sigma)) + exp(-(x+mu)*(x+mu)/(2.*sigma*sigma));
}

double psi_squared(double x, double mu, double sigma) {
   return pow(psi_T(x, mu, sigma), 2);
}

double H_psi (double x, double mu, double sigma) {
   return pow(x, 4) - 5./2.*x*x + 1/(2.*sigma*sigma * psi_T(x, mu, sigma))*((1 - (x-mu)*(x-mu)/(sigma*sigma))*exp(-(x-mu)*(x-mu)/(2.*sigma*sigma)) + (1-(x+mu)*(x+mu)/(sigma*sigma))*exp(-(x+mu)*(x+mu)/(2*sigma*sigma)));
}

double equilibrazione(Random& rnd, double& x, double mu, double sigma, int L, double delta){
        double accept = 0.; 
        double reject = 0.;
    for (int j=0; j<L; j++){
        double x_new = x + rnd.Rannyu(-delta, delta);

        double x_old = x;

        double a_eq = min(1., psi_squared(x_new, mu, sigma)/psi_squared(x_old, mu, sigma));

        double acc = rnd.Rannyu();

        if(acc <= a_eq) {
         x = x_new;

         accept ++;
        } else{
         reject ++;
        }
    }
    cout << "Acceptance equilibration: " << accept/(accept+reject)*100 << "%" << endl;
    cout << x << endl;

    return x;

}


double Metropolis(Random& rnd, double& x, double mu, double sigma, double& accept, double& reject, int L, double delta){
       double sum1 = 0;

    for (int j=0; j<L; j++){
        double x_new;

        x_new = x + rnd.Rannyu(-delta, delta);
      
        double x_old = x;

        double a_GS = min(1., psi_squared(x_new, mu, sigma)/psi_squared(x_old, mu, sigma));

        double acc = rnd.Rannyu();

        if(acc <= a_GS) {
         x = x_new;

         accept ++;
        } else {reject ++;} 
        sum1 += H_psi(x, mu, sigma);
    }

    return sum1;
}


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


int  M = 1000000;
int N = 100;
int L = M/N;

double x = 0.;
double mu = -0.790927;
double sigma = 0.626137;

double accept = 0.;
double reject = 0.;

vector<double> ave, av2, sum_prog, su2_prog, err_prog;

ofstream file_psi("psi.dat");

if(!file_psi.is_open()){
   cerr << "Errore nell'apertura del file psi.dat" << endl;
   return -1;
}

double x_start = equilibrazione(rnd, x, mu, sigma, 10000, 2.5);

for (int i=0; i<N; i++){
    double sum1 = Metropolis(rnd, x_start, mu, sigma, accept, reject, L, 2.5);

    ave.push_back(sum1/L);
    av2.push_back(pow(ave[i], 2));
}

cout << "Accettanza Metropolis: " << (accept*100)/(accept+reject) << endl;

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

if(file_psi.is_open()){
   for(size_t i=0; i<sum_prog.size(); i++){
      file_psi << i+1 << ' ' << sum_prog[i] << ' ' << err_prog[i] << endl;
   }
   file_psi.close();
   cout << "Dati funzioni d'onda scritti con successo!" << endl;
} else {
   cerr << "Errore nell'apertura del file" << endl;
}


rnd.SaveSeed();
return 0;


}
