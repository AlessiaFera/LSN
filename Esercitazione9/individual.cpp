#include <cstdlib>
#include <string>
#include "individual.h"

using namespace std;
using namespace arma;

void Individual :: initialize(int dim) {
    _ndim = dim;
    _path.zeros(_ndim);

    for(int i=0; i<_ndim; i++) _path(i) = i;

    _loss = 0.0;
}

bool Individual :: check() {
    bool valid = true;

    if(_path.n_elem != _ndim)    valid = false;         // Controlla la lunghezza del cromosoma

    if(_path(0) != 0)   valid = false;                  // Controlla che la città 0 rimanga in prima posizione

    uvec indicatore(_ndim, fill::zeros);
    for(int i = 0; i<(int)_path.n_elem; i++){
        int c = _path(i);

        if(c >= _ndim) valid = false;                   // Città inesistente

        else if (indicatore(c) == 1)    valid = false;              // Città ripetuta

        else    indicatore(c) = 1;                                  // Segno la città c come vista
    }

    return valid;

}

void Individual :: setloss(double loss) {
    _loss = loss;
}

double Individual :: getloss() {
    return _loss;
}

int Individual :: getcity(int i) {
    return _path(i);
}

void Individual :: setcity(int i, int city) {
    _path(i) = city;
}

int Individual :: getndim() {
    return _ndim;
}

void Individual :: print() {
    cout << "Il percorso è: ";
    for(int i = 0; i < (int)_path.n_elem; i++){
        cout << _path(i) << " ";
    }
cout << endl;
}

//Mutazioni

void Individual :: permutazione(int i, int j) {
    if (i == 0 || j == 0) {                       // La città 0 non si tocca
        cerr << "Errore permutazione: posizione 0 non permessa" << endl;
        return;
    }

    int temp = _path(i);
    _path(i) = _path(j);
    _path(j) = temp;
}

void Individual :: shift(int start, int m, int n) {
    if (start < 1 || start + m + n > _ndim) {        // Non toccare la città 0 e non uscire dal vettore
        cerr << "Errore shift: parametri non validi" << endl;
        return;
    }

    uvec old = _path;

    for(int k = 0; k<m; k++)    _path(start + k + n) = old(start + k);     // Il blocco avanza di n
    for(int k = 0; k<n; k++)    _path(start + k) = old(start + m + k);     // Le n città successive arretrano di m
}

void Individual :: shift_perm(int start1, int start2, int m) {
    if (start1 < 1 || start2 < 1 ||                       // Non toccare la città 0
        start1 + m > _ndim || start2 + m > _ndim ||       // Non uscire dal vettore
        abs(start1 - start2) < m) {                       // I due blocchi non si sovrappongono
        cerr << "Errore shift_perm: parametri non validi" << endl;
        return;
    }

    uvec old = _path;
    for(int k=0; k<m ; k++) {
        _path(start2 + k) = old(start1 + k);
        _path(start1 + k) = old(start2 + k);
    }
}

void Individual :: inversion(int start, int m) {
    if(start < 1 || start + m > _ndim || m > _ndim - 2) {   // Città 0 ferma, dentro il vettore, no inversione totale
        cerr << "Errore inversione: parametri non validi" << endl;
        return;
    }

    uvec old = _path;
    for(int k=0; k<m; k++) {
        _path(start + k) = old(start + m -1 - k);
    }
}
