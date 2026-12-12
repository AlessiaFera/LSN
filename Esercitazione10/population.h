#ifndef __population__
#define __population__

#include <iostream>
#include <iomanip>
#include <fstream>
#include <string>
#include <armadillo>
#include <stdlib.h> //exit
#include "individual.h"
#include "city.h"
#include "random.h"

using namespace std;
using namespace arma;

class Population {
private:
    int _ndim;                                  // Numero di città
    int _nind;                                  // Numero di individui nella popolazione
    int _ngen;                                  // Numero generazioni
    int _nmigr;                                 // Numero migrazioni
    int _geometry;                              // Disposizione delle città: 0 = circonferenza, 1 = quadrato
    int _rank;                                  // Indice del continente (rank MPI)
    int _size;                                   // Numero di continenti (processi MPI)
    double _p_perm;                             // Probabilità della permutazione di due città
    double _p_shift;                            // Probabilità dello shift
    double _p_shiftperm;                        // Probabilità dello scambio di blocchi
    double _p_inv;                              // Probabilità dell'inversione
    double _p_cross;                            // Probabilità del crossover
    double _p_sel;                              // Esponente p della selezione: j = int(M * r^p)

    Random _rnd;                                // Generatore di numeri casuali
    field <City> _city;                         // Coordinate delle città
    field <Individual> _pop;                    // Popolazione

public:
    void initialize(int rank, int size);                                      // Legge input.dat; crea le città; crea e mescola la popolazione iniziale; controlla con check
    double loss(Individual& ind);                           // Calcola e salva la loss dell'individuo
    void sort();                                            // Ordina la popolazione
    int selection();                                        // Seleziona l'individuo
    void crossover(Individual& son1, Individual& son2);     // Crossover
    void mutate(Individual& ind);                           // Applica le mutazioni con le loro probabilità
    void new_generation();                                  // Crea la nuova generazione e sostituisce la vecchia
    void migrate();                                         // Migrazione: scambia il miglior individuo con un altro continente scelto a caso
    int get_ngen();                                         // Restituisce il numero di generazioni
    int get_nmigr();                                        // Restituisce il numero di migrazioni
    double get_best_loss();
    void write_cities();                                    // Scrive le coordinate delle città
    void write_loss(int gen);                               // Scrive L migliore e <L> sulla metà migliore
    void write_best_path();                                 // Scrive il percorso migliore
};

#endif // __population__