#include <iostream>
#include <fstream>
#include <string>
#include "random.h"
#include <cmath>
#include <vector>
#include <algorithm>
#include <stdexcept>

using namespace std;

struct posizione {
    double x, y, z;
};

double r (const posizione& pos) {
   return sqrt(pos.x*pos.x + pos.y*pos.y + pos.z*pos.z);
}

//modulo quadro della funzione d'onda nel GS
double p_GS(const posizione& pos){
   return 1/M_PI * exp(-2*r(pos));
}

//modulo quadro della funzione d'onda nello stato 2p
double p_2p(const posizione& pos) {
    double R = r(pos);
   return 1./64. * 2./M_PI * exp(- R) * pos.z*pos.z;
}

posizione equilibrazione(Random& rnd, posizione& pos, int L, double delta, double (*p)(const posizione&), string distribuzione){
        double accept = 0.; 
        double reject = 0.;
    for (int j=0; j<L; j++){
      posizione pos_new;

      if (distribuzione == "uniforme"){
        pos_new = {
            pos.x + rnd.Rannyu(-delta, delta),
            pos.y + rnd.Rannyu(-delta, delta),
            pos.z + rnd.Rannyu(-delta, delta)
        };
      } else if(distribuzione == "Gauss"){
         pos_new = {
            pos.x + rnd.Gauss(0., delta),
            pos.y + rnd.Gauss(0., delta),
            pos.z + rnd.Gauss(0., delta)
        };
      } else {
         cerr << "Errore: distribuzione non riconosciuta: "
         << distribuzione << endl;
         throw invalid_argument("Distribuzione non valida");
      }
        posizione pos_old = pos;


        double a_eq = min(1., p(pos_new)/p(pos_old));

        double acc = rnd.Rannyu();

        if(acc <= a_eq) {
         pos = pos_new;

         accept ++;
        } else{
            reject ++;
        }
    }
    cout << "Acceptance equilibration: " << accept/(accept+reject)*100 << "%" << endl;
    cout << pos.x << ' ' << pos.y << ' ' << pos.z << endl;
    cout << r(pos) << endl;

    return pos;

}


double Metropolis(Random& rnd, posizione& pos, double& accept, double& reject, int L, double delta, ofstream& file, double (*p)(const posizione&), string distribuzione){
       double sum1 = 0;

    for (int j=0; j<L; j++){
      posizione p_new;

      if(distribuzione == "uniforme"){
        p_new = {
            pos.x + rnd.Rannyu(-delta, delta),
            pos.y + rnd.Rannyu(-delta, delta),
            pos.z + rnd.Rannyu(-delta, delta)
        };
      } else if(distribuzione == "Gauss"){
         p_new = {
            pos.x + rnd.Gauss(0., delta),
            pos.y + rnd.Gauss(0., delta),
            pos.z + rnd.Gauss(0., delta)
         };
      }  else {
         cerr << "Errore: distribuzione non riconosciuta: "
         << distribuzione << endl;
         throw invalid_argument("Distribuzione non valida");
      }
        posizione p_old = pos;

        double a_GS = min(1., p(p_new)/p(p_old));

        double acc = rnd.Rannyu();

        if(acc <= a_GS) {
         pos = p_new;

         accept ++;
        } else {reject ++;} 
        sum1 += r(pos);
        file << pos.x << " " << pos.y << " " << pos.z << endl;
    }

    return sum1;
}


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


int  M = 1000000;
int N = 100;
int L = M/N;

posizione pos = {0., 0., 0.};
posizione pos_Gauss = {0., 0., 0.};
posizione pos_2p = {0., 0., 1.};
posizione pos_2p_Gauss = {0., 0., 1.};

double accept = 0., accept_Gauss = 0., accept_2p = 0., accept_2p_Gauss = 0.;
double reject = 0., reject_Gauss = 0., reject_2p = 0., reject_2p_Gauss = 0.;

vector<double> ave, av2, sum_prog, su2_prog, err_prog;
vector<double> ave_Gauss, av2_Gauss, sum_prog_Gauss, su2_prog_Gauss, err_prog_Gauss;
vector<double> ave_2p, av2_2p, sum_prog_2p, su2_prog_2p, err_prog_2p;
vector<double> ave_2p_Gauss, av2_2p_Gauss, sum_prog_2p_Gauss, su2_prog_2p_Gauss, err_prog_2p_Gauss;

ofstream file_pos("posizioni.dat");
ofstream file_pos_Gauss("posizioni_Gauss.dat");
ofstream file_xyz("xyz.dat");
ofstream file_xyz_Gauss("xyz_Gauss.dat");
ofstream file_pos2p("posizioni-2p.dat");
ofstream file_pos2p_Gauss("posizioni-2p-Gauss.dat");
ofstream file_xyz_2p("xyz_2p.dat");
ofstream file_xyz_2p_Gauss("xyz_2p_Gauss.dat");

if(!file_pos.is_open()){
   cerr << "Errore nell'apertura del file pos.dat" << endl;
   return -1;
}

if(!file_pos_Gauss.is_open()){
   cerr << "Errore nell'apertura del file pos.dat" << endl;
   return -1;
}

if(!file_xyz.is_open()){
   cerr << "Errore nell'apertura del file xyz.dat" << endl;
   return -1;
}

if(!file_xyz_Gauss.is_open()){
   cerr << "Errore nell'apertura del file xyz.dat" << endl;
   return -1;
}

if(!file_pos2p.is_open()){
   cerr << "Errore nell'apertura del file pos.dat" << endl;
   return -1;
}

if(!file_pos2p_Gauss.is_open()){
   cerr << "Errore nell'apertura del file pos.dat" << endl;
   return -1;
}

if(!file_xyz_2p.is_open()){
   cerr << "Errore nell'apertura del file xyz.dat" << endl;
   return -1;
}

if(!file_xyz_2p_Gauss.is_open()){
   cerr << "Errore nell'apertura del file xyz.dat" << endl;
   return -1;
}


posizione pos_start = equilibrazione(rnd, pos, 10000, 1.25, p_GS, "uniforme");
posizione pos_start_Gauss = equilibrazione(rnd, pos_Gauss, 10000, 0.75, p_GS, "Gauss");
posizione pos_2p_start = equilibrazione(rnd, pos_2p, 10000, 3.0, p_2p, "uniforme");
posizione pos_2p_start_Gauss = equilibrazione(rnd, pos_2p_Gauss, 10000, 2.0, p_2p, "Gauss");


for (int i=0; i<N; i++){
   double sum1 = Metropolis(rnd, pos_start, accept, reject, L, 1.25, file_xyz, p_GS, "uniforme");
   double sum1_Gauss = Metropolis(rnd, pos_start_Gauss, accept_Gauss, reject_Gauss, L, 0.75, file_xyz_Gauss, p_GS, "Gauss");

   double sum1_2p = Metropolis(rnd, pos_2p_start, accept_2p, reject_2p, L, 3.0, file_xyz_2p, p_2p, "uniforme");
   double sum1_2p_Gauss = Metropolis(rnd, pos_2p_start_Gauss, accept_2p_Gauss, reject_2p_Gauss, L, 2.0, file_xyz_2p_Gauss, p_2p, "Gauss");

   ave.push_back(sum1/L);
   av2.push_back(pow(ave[i], 2));
   ave_Gauss.push_back(sum1_Gauss/L);
   av2_Gauss.push_back(pow(ave_Gauss[i], 2));

   ave_2p.push_back(sum1_2p/L);
   av2_2p.push_back(pow(ave_2p[i], 2));
   ave_2p_Gauss.push_back(sum1_2p_Gauss/L);
   av2_2p_Gauss.push_back(pow(ave_2p_Gauss[i], 2));
}
file_xyz.close();
file_xyz_Gauss.close();
file_xyz_2p.close();
file_xyz_2p_Gauss.close();

cout << "Accettanza 1s caso uniforme: " << (accept * 100)/(accept + reject)  << endl;
cout << "Accettanza 1s caso gaussiano: " << (accept_Gauss * 100)/(accept_Gauss + reject_Gauss)  << endl;

cout << "Accettanza 2p caso uniforme: " << (accept_2p * 100)/(accept_2p + reject_2p) << endl;
cout << "Accettanza 2p caso gaussiano: " << (accept_2p_Gauss * 100)/(accept_2p_Gauss + reject_2p_Gauss) << endl;


for (int i=0; i<N; i++){
   double sum = 0;
   double sum2 = 0;
   double sum_Gauss = 0;
   double sum2_Gauss = 0;

   double sum_2p = 0;
   double sum2_2p = 0;
   double sum_2p_Gauss = 0;
   double sum2_2p_Gauss = 0;


    for (int j=0; j<i+1; j++){
      sum += ave[j];
      sum2 += av2[j];
      sum_Gauss += ave_Gauss[j];
      sum2_Gauss += av2_Gauss[j];

      sum_2p += ave_2p[j];
      sum2_2p += av2_2p[j];
      sum_2p_Gauss += ave_2p_Gauss[j];
      sum2_2p_Gauss += av2_2p_Gauss[j];
   }
   sum_prog.push_back(sum/(i+1));
   su2_prog.push_back(sum2/(i+1));
   err_prog.push_back(error(sum_prog, su2_prog, i));
   sum_prog_Gauss.push_back(sum_Gauss/(i+1));
   su2_prog_Gauss.push_back(sum2_Gauss/(i+1));
   err_prog_Gauss.push_back(error(sum_prog_Gauss, su2_prog_Gauss, i));

   sum_prog_2p.push_back(sum_2p/(i+1));
   su2_prog_2p.push_back(sum2_2p/(i+1));
   err_prog_2p.push_back(error(sum_prog_2p, su2_prog_2p, i));
   sum_prog_2p_Gauss.push_back(sum_2p_Gauss/(i+1));
   su2_prog_2p_Gauss.push_back(sum2_2p_Gauss/(i+1));
   err_prog_2p_Gauss.push_back(error(sum_prog_2p_Gauss, su2_prog_2p_Gauss, i));

}


for(size_t i=0; i<sum_prog.size(); i++){
       file_pos << i+1 << ' ' << sum_prog[i] << ' ' << err_prog[i] << endl;
    }
    file_pos.close();
cout << "Dati posizioni scritti con successo!" << endl;


for(size_t i=0; i<sum_prog_Gauss.size(); i++){
       file_pos_Gauss << i+1 << ' ' << sum_prog_Gauss[i] << ' ' << err_prog_Gauss[i] << endl;
    }
file_pos_Gauss.close();
cout << "Dati posizioni Gauss scritti con successo!" << endl;


for(size_t i=0; i<sum_prog_2p.size(); i++){
      file_pos2p << i+1 << ' ' << sum_prog_2p[i] << ' ' << err_prog_2p[i] << endl;
   }
file_pos2p.close();
cout << "Dati posizioni-2p scritti con successo!" << endl;


for(size_t i=0; i<sum_prog_2p_Gauss.size(); i++){
      file_pos2p_Gauss << i+1 << ' ' << sum_prog_2p_Gauss[i] << ' ' << err_prog_2p_Gauss[i] << endl;
   }
file_pos2p_Gauss.close();
cout << "Dati posizioni-2p-Gauss scritti con successo!" << endl;



rnd.SaveSeed();
return 0;

}