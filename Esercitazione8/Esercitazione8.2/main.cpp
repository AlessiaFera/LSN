#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>
#include <algorithm>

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

double equilibrazione(Random& rnd, double x, double mu, double sigma, int L, double delta){
    for (int j=0; j<L; j++){
        double x_new = x + rnd.Rannyu(-delta, delta);

        double x_old = x;

        double a_eq = min(1., psi_squared(x_new, mu, sigma)/psi_squared(x_old, mu, sigma));

        double acc = rnd.Rannyu();

        if(acc <= a_eq) {
         x = x_new;
        }
    }

    return x;
}

pair <double, double> valuta_H_mean(Random& rnd, double mu, double sigma, int M, int N, double delta){
    int L = M/N;
    double x = equilibrazione(rnd, fabs(mu), mu, sigma, 10000, delta);
    double sum = 0.;
    double sum2 = 0.;

    for (int i=0; i<N; i++) {
        double sum1 = 0.;

        for (int j=0; j<L; j++){
            double x_new;

            x_new = x + rnd.Rannyu(-delta, delta);
        
            double x_old = x;

            double a_GS = min(1., psi_squared(x_new, mu, sigma)/psi_squared(x_old, mu, sigma));

            double acc = rnd.Rannyu();

            if(acc <= a_GS) {
            x = x_new;
            } 
            sum1 += H_psi(x, mu, sigma);
        }

        double ave_block = sum1/L;
        sum += ave_block;
        sum2 += ave_block * ave_block;
    }

    double mean = sum/N;
    double err_mean = sqrt((sum2/N - mean * mean) / (N-1));
    return {mean, err_mean};
}

double Metropolis_db(Random& rnd, double& x, double mu, double sigma, double& accept, double& reject, int L, double delta, ofstream& file_x){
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
        file_x << x << '\n';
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


double mu = 1., mu_new = 0.;
double sigma = 1., sigma_new = 0.;

double accept_SA = 0., accept_db = 0.;
double reject_SA = 0., reject_db = 0.;

double T = 1.;
double alpha = 0.97;

int M = 1000000;
int N = 100;
int L = M/N;

vector<double> ave, av2, sum_prog, su2_prog, err_prog;

ofstream file_H_SA("H_SA.dat");
ofstream file_H_db("H_db.dat");
ofstream file_param("parametri.dat");
ofstream file_psi("psi.dat");

if(!file_H_SA.is_open()){
   cerr << "Errore nell'apertura del file H_SA.dat" << endl;
   return -1;
}

if(!file_H_db.is_open()){
   cerr << "Errore nell'apertura del file H_db.dat" << endl;
   return -1;
}

if(!file_param.is_open()){
   cerr << "Errore nell'apertura del file parametri.dat" << endl;
   return -1;
}

if(!file_psi.is_open()){
   cerr << "Errore nell'apertura del file psi.dat" << endl;
   return -1;
}

pair<double, double> r_old = valuta_H_mean(rnd, mu, sigma, M, N, 2.5);
double H_old = r_old.first;
double error_H_old = r_old.second;

for (int i=0; i<175; i++) {
    int N_step = (int) (30 * sqrt(1./T));
    for (int k=0; k<N_step; k++) {
        mu_new = mu + rnd.Rannyu(-0.1, 0.1);
        sigma_new = sigma + rnd.Rannyu(-0.1, 0.1);
        if (sigma_new < 0.2) continue;
        pair<double, double> r_new = valuta_H_mean(rnd, mu_new, sigma_new, M, N, 2.5);
        double H_new = r_new.first;
        double error_H_new = r_new.second;
        double a = min(1., exp((H_old-H_new)/T));
        double acc = rnd.Rannyu();
        if(acc<=a) {
            mu = mu_new;
            sigma = sigma_new;
            H_old = H_new;
            error_H_old = error_H_new;
            accept_SA ++;
        } else {reject_SA ++;}
    }
    file_H_SA << T << ' ' << H_old << ' ' << error_H_old << endl;
    file_param << mu << ' ' << sigma << endl;
    T *= alpha;
}

cout << "Parametri finali SA: mu = " << mu << ", sigma = " << sigma << endl;
cout << "Accettanza SA: " << (accept_SA*100)/(accept_SA+reject_SA) << "%" << endl;

double x_start = equilibrazione(rnd, fabs(mu), mu, sigma, 10000, 2.5);

for (int i=0; i<N; i++){
    double sum1 = Metropolis_db(rnd, x_start, mu, sigma, accept_db, reject_db, L, 2.5, file_psi);

    ave.push_back(sum1/L);
    av2.push_back(pow(ave[i], 2));
}

file_psi.close();

cout << "Accettanza Metropolis: " << (accept_db*100)/(accept_db+reject_db) << endl;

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

if(file_H_db.is_open()){
   for(size_t i=0; i<sum_prog.size(); i++){
      file_H_db << i+1 << ' ' << sum_prog[i] << ' ' << err_prog[i] << endl;
   }
   file_H_db.close();
   cout << "Dati funzioni d'onda scritti con successo!" << endl;
} else {
   cerr << "Errore nell'apertura del file" << endl;
}




rnd.SaveSeed();
return 0;
}

