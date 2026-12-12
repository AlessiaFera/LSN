#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>
#include "mpi.h"
#include "population.h"
#include "individual.h"
#include "city.h"

using namespace std;
using namespace arma;


void Population :: initialize(int rank, int size) {
    _rank = rank;
    _size = size;

    int p1, p2; // Read from ../INPUT/Primes a pair of numbers to be used to initialize the RNG
    ifstream Primes("Primes");
    for (int i = 0; i <= rank; i++) Primes >> p1 >> p2;
    Primes.close();
    int seed[4]; // Read the seed of the RNG
    ifstream Seed("seed.in");
    Seed >> seed[0] >> seed[1] >> seed[2] >> seed[3];
    _rnd.SetRandom(seed,p1,p2);
    Seed.close();

    ifstream input("input.dat");
    if (!input.is_open()) {                       // Controllo che il file esista
    cerr << "Errore: impossibile aprire input.dat" << endl;
    exit(1);
    }

    string property;
    while (input >> property) {
        if (property == "NCITY") {
            input >> _ndim;
        } else if (property == "NIND") {
            input >> _nind;
        } else if (property == "NGEN") {
            input >> _ngen;
        } else if (property == "NMIGR") {
            input >> _nmigr;
        }
            else if (property == "GEOMETRY") {
            input >> _geometry;
        } else if (property == "P_PERM") {
            input >> _p_perm;
        } else if (property == "P_SHIFT") {
            input >> _p_shift;
        } else if (property == "P_SHIFTPERM") {
            input >> _p_shiftperm;
        } else if (property == "P_INV") {
            input >> _p_inv;
        } else if (property == "P_CROSS") {
            input >> _p_cross;
        } else if (property == "P_SEL") {
            input >> _p_sel;
        } else if (property == "ENDINPUT") {
            break;
        } else {
            cerr << "Errore: parola chiave sconosciuta" << property << endl;
        }
    }
    input.close();

    mat coord(_ndim, 2);        // Coordinate di appoggio: riga i = città i, colonna 0 = x, colonna 1 = y

    if(_rank == 0) {              // Solo il rank 0 genera le città
        if(_geometry == 2) {
            ifstream cap("cap_prov_ita.dat");
            if (!cap.is_open()) {                       // Controllo che il file esista
                cerr << "Errore: impossibile aprire cap_prov_ita.dat" << endl;
                exit(1);
            }
            
            for(int i=0; i<_ndim; i++) {
                cap >> coord(i, 0) >> coord(i, 1);
            }

            if(cap.fail()) {                               // Il file ha meno righe di _ndim
                cerr << "Errore: lettura di cap_prov_ita.dat non riuscita" << endl;
                exit(1);
            }
            cap.close();
        } else { 
            for(int i=0; i<_ndim; i++) {
                if(_geometry == 0) {    // Circonferenza
                    double theta = _rnd.Rannyu(0.0, 2*M_PI);
                    coord(i, 0) = cos(theta);
                    coord(i, 1) = sin(theta);
                } else if (_geometry == 1) {                // Quadrato
                    coord(i, 0) = _rnd.Rannyu(-1.0, 1.0);
                    coord(i, 1) = _rnd.Rannyu(-1.0, 1.0);
                } 
            }
        }
    }

    MPI_Bcast(&coord(0,0), coord.n_elem, MPI_DOUBLE, 0, MPI_COMM_WORLD);      // Rank 0 manda le coordinate a tutti

    _city.set_size(_ndim);      // Creo il campo che contiene _ndim città

    for(int i=0; i<_ndim; i++) {    // Tutti riempiono le città con le stesse coordinate
        _city(i).initialize();
        _city(i).setposition(0, coord(i,0));
        _city(i).setposition(1, coord(i,1));
    }

    if(_rank == 0)  write_cities();

    _pop.set_size(_nind);
    for(int k=0; k<_nind; k++) {
        _pop(k).initialize(_ndim);

        for(int n=0; n<10*_ndim; n++) {
            int i = _rnd.Rannyu(1., _ndim);
            int j = _rnd.Rannyu(1., _ndim);
            _pop(k).permutazione(i, j);
        }
        if (!_pop(k).check()) {                          // Se l'individuo non è valido mi fermo
        cerr << "Errore: individuo " << k << " non valido nella popolazione iniziale" << endl;
        _pop(k).print();
        exit(1);
        }

        loss(_pop(k));
    }
    sort();

    ofstream coutl("loss_" + to_string(_rank) + ".dat");
    coutl << "#gen       L_best      <L>_best_half" << endl;
    coutl.close();
}

double Population:: loss(Individual& ind) {
    double L = 0.;
    for (int i = 0; i < _ndim; i++) {
        int a = ind.getcity(i);                  // città alla tappa i
        int b = ind.getcity((i + 1) % _ndim);    // città alla tappa successiva (% per tornare alla 0)

        double dx = _city(b).getposition(0) - _city(a).getposition(0);                         // x di b meno x di a
        double dy = _city(b).getposition(1) - _city(a).getposition(1);                         // y di b meno y di a

        L += sqrt(dx*dx + dy*dy);                              
    }
    ind.setloss(L);                              // salvo la loss nell'individuo
    return L;    
}

void Population :: sort() {
    vec L(_nind);
    for(int i=0; i<_nind; i++) {
        L(i) = _pop(i).getloss();
    }

    uvec idx = sort_index(L);
    field<Individual> newpop(_nind);

    for(int r=0; r<_nind; r++) {
        newpop(r) = _pop(idx(r));
    }

    _pop = newpop;

}

int Population :: selection() {
    int j = int(_nind * pow(_rnd.Rannyu(), _p_sel));

    return j;
}

void Population :: crossover(Individual& son1, Individual& son2) {
    Individual mother = son1;          // Copia della madre da non modificare
    Individual father = son2;          // Copia del padre da non modificare

    int cut = int(_rnd.Rannyu(1, _ndim));  // Punto di taglio casuale tra 1 e _ndim-1

    uvec presenti_m(_ndim, fill::zeros);    // Segna le città presenti in mother dalla posizione 0 a cut-1
    uvec presenti_f(_ndim, fill::zeros);    // Segna le città presenti in father dalla posizione 0 a cut-1

    int pos = cut;
    for(int i=0; i<cut; i++) {                  // Attua il crossover sul primo figlio
        presenti_m(mother.getcity(i)) = 1;      // Segna le città presenti in mother prima del taglio
    }
    for(int i=0; i<_ndim; i++) {                // Completa son1 dopo il taglio con le città mancanti, nell'ordine di father
        int c = father.getcity(i);

        if(presenti_m(c) == 0) {
            son1.setcity(pos, c);
            pos ++;
        }
    }

    pos = cut;                                  // Riparto dalla prima casella dopo il taglio e ripeto per son2
    for(int i=0; i<cut; i++) {
        presenti_f(father.getcity(i)) = 1;
    }
    for(int i=0; i<_ndim; i++) {
        int c = mother.getcity(i);

        if(presenti_f(c) == 0) {
            son2.setcity(pos, c);
            pos ++;
        }
    }
}

void Population :: mutate(Individual& ind) {
    if(_rnd.Rannyu() < _p_perm) {               // Esegue la permutazione con probabilità _p_perm
        int i = int(_rnd.Rannyu(1.0, _ndim));
        int j = int(_rnd.Rannyu(1.0, _ndim));
        ind.permutazione(i, j);

        if(!ind.check()) {
            cerr << "Errore: individuo non valido dopo la permutazione (i=" << i << ", j=" << j << ")" << endl;
            ind.print();
            exit(1);
        }
    }

    if(_rnd.Rannyu() < _p_shift) {
        int start = int(_rnd.Rannyu(1.0, _ndim-1));
        int m = int(_rnd.Rannyu(1.0, _ndim-start));
        int n = int(_rnd.Rannyu(1.0, _ndim-start-m+1));

        ind.shift(start, m, n);

        if(!ind.check()) {
            cerr << "Errore: individuo non valido dopo lo shift (start=" << start << ", m=" << m << ", n=" << n << ")" << endl;
            ind.print();
            exit(1);
        }
    }

    if(_rnd.Rannyu() < _p_shiftperm) {
        int start1 = int(_rnd.Rannyu(1.0, _ndim-1));
        int start2 = int(_rnd.Rannyu(start1+1, _ndim));
        int m_max = min(start2-start1, _ndim-start2);
        int m = int(_rnd.Rannyu(1.0, m_max+1));

        ind.shift_perm(start1, start2, m);

        if(!ind.check()) {
            cerr << "Errore: individuo non valido dopo lo shift_perm (start1=" << start1 << ", start2=" << start2 << ", m=" << m << ")" << endl;
            ind.print();
            exit(1);
        }
    }

    if(_rnd.Rannyu() < _p_inv) {
        int start = int(_rnd.Rannyu(1.0, _ndim-1));
        int m_max = min(_ndim-start, _ndim-2);
        int m = int(_rnd.Rannyu(2.0, m_max+1));

        ind.inversion(start, m);

        if(!ind.check()) {
            cerr << "Errore: individuo non valido dopo l'inversion (start=" << start << ", m=" << m << ")" << endl;
            ind.print();
            exit(1);
        }
    }
}

void Population :: new_generation() {
    field<Individual> newpop(_nind);        // Creo una popolazione d'appoggio

    for(int k=0; k<_nind; k+=2) {
        int i_m = selection();
        int i_f = selection();

        Individual son1 = _pop(i_m);
        Individual son2 = _pop(i_f);

        if(_rnd.Rannyu() < _p_cross) {
            crossover(son1, son2);

            if(!son1.check() || !son2.check()) {
                cerr << "Errore: figlio non valido dopo il crossover" << endl;
                son1.print();
                son2.print();
                exit(1);
            }
        }

        mutate(son1);
        mutate(son2);

        loss(son1);
        loss(son2);

        newpop(k) = son1;
        if(k+1<_nind)   newpop(k+1) = son2;
    }

    _pop = newpop;

    sort();
}

void Population :: migrate() {
    vector<int> perm(_size);
    for (int i = 0; i < _size; i++) perm[i] = i;          // Tutti: [0, 1, 2, ..., _size-1]

    if (_rank == 0) {                                     // Solo il rank 0 mescola
        for (int n = 0; n < 10*_size; n++) {              // Un po' di scambi casuali
            int i = int(_rnd.Rannyu(0., _size));
            int j = int(_rnd.Rannyu(0., _size));
            swap(perm[i], perm[j]);
        }
    }

    MPI_Bcast(&perm[0], _size, MPI_INT, 0, MPI_COMM_WORLD);  // Tutti ricevono lo stesso perm

    int p = 0;
    int comp;       // Rank del continente compagno
    for(int i=0; i<_size; i++) {
        if (perm[i] == _rank)   p = i;      // Posizione del mio rank in perm
    }

    if (p == _size-1 && _size % 2 != 0) return;   // Ultimo senza compagno: niente scambio

    if(p % 2 == 0)  comp = perm[p+1];
    else comp = perm[p-1];


    vector<int> send(_ndim), rec(_ndim);
    for(int i=0; i<_ndim; i++) {
        send[i] = _pop(0).getcity(i);       // Miglior percorso
    }

    MPI_Request req;
    MPI_Status stat;

    MPI_Isend(&send[0],  _ndim, MPI_INT, comp, 0, MPI_COMM_WORLD, &req);   // Avvio l'invio
    MPI_Recv (&rec[0], _ndim, MPI_INT, comp, 0, MPI_COMM_WORLD, &stat);  // Ricevo dal compagno
    MPI_Wait (&req, &stat);                                                 // Aspetto che l'invio sia comlpetato

    for(int i=0; i<_ndim; i++)  _pop(_nind-1).setcity(i, rec[i]);

    if(!_pop(_nind-1).check()) {
        cerr << "Errore: individuo non valido dopo la migrazione (rank " << _rank << ")" << endl;
        _pop(_nind-1).print();
        exit(1);
    }

    loss(_pop(_nind-1));

    sort();

}

int Population :: get_ngen() {
    return _ngen;
}

int Population :: get_nmigr() {
    return _nmigr;
}

double Population :: get_best_loss() {
    return _pop(0).getloss();
}

void Population :: write_cities() {
    ofstream outc("cities.dat");
    outc << "#      x       y" << endl;
    for(int i=0; i<_ndim; i++) {
        outc << i << " " << _city(i).getposition(0) << " " << _city(i).getposition(1) << endl;
    }
}

void Population :: write_loss(int gen) {
    double L_mean = 0.0;
    for(int i=0; i<_nind/2; i++) {
        L_mean += _pop(i).getloss();
    }
    L_mean /= _nind/2;

    ofstream coutl("loss_" + to_string(_rank) + ".dat", ios::app);
    coutl << setw(12)  << gen
          << setw(12) << _pop(0).getloss()
          << setw(12) << L_mean << endl;
    
    coutl.close();
}

void Population :: write_best_path() {
    ofstream coutbp("best_path_" + to_string(_rank) + ".dat");
    coutbp << "# Tappa      Città       x       y" << endl;
    for(int i=0;  i<_ndim; i++) {
        int c = _pop(0).getcity(i);
        coutbp << setw(12) << i
               << setw(12) << c
               << setw(12) << _city(c).getposition(0)
               << setw(12) << _city(c).getposition(1) << endl;
    }
    int e = _pop(0).getcity(0);
    coutbp << setw(12) << _ndim
            << setw(12) << e
            << setw(12) << _city(e).getposition(0)
            << setw(12) << _city(e).getposition(1) << endl;
    coutbp.close();
}


