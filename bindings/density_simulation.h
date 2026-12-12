/**
 * @file density_simulation.h
 * @brief Fonctions C++ ajoutées pour les bindings SWIG du module density_simulation.
 * @details Inclus par density_simulation.i, avec basis.hpp et simulation.hpp :
 *          SWIG expose donc à Python la classe Basis, les fonctions rho_* et
 *          les fonctions de ce fichier.
 * @date 2026-11-25
 * @copyright Copyright (c) 2026
 */
#ifndef MYCLASS_H
#define MYCLASS_H

#include <armadillo>
#include "basis.hpp"
#include "simulation.hpp"

/**
 * @brief Charge une matrice Armadillo écrite au format arma_ascii (data/rho.arma)
 * @param mat matrice remplie par l'appel ; côté Python, un tableau NumPy
 *            d'ordre Fortran (np.zeros((1, 1), order="F")), redimensionné par l'appel
 * @param filename chemin du fichier, relatif au répertoire courant
 * @pre le tableau NumPy passé est d'ordre Fortran (armanpy refuse sinon)
 * @post mat contient la matrice du fichier (374 x 374 pour rho.arma)
 * @note Python : M = np.zeros((1, 1), order="F"); arma_load_mat(M, "data/rho.arma")
 */
void arma_load_mat(arma::mat &mat, char* filename) {
    mat.load(filename, arma::arma_ascii);
}

#endif
