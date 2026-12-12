/**
 * @file density_simulation.i
 * @brief Interface SWIG du module Python density_simulation.
 * @details Expose Basis (basis.hpp), les fonctions rho_* (simulation.hpp) et
 *          arma_load_mat (density_simulation.h). armanpy.i convertit les
 *          tableaux NumPy en arma::vec / arma::mat et inversement. Les
 *          exceptions C++ deviennent des exceptions Python (RuntimeError,
 *          IndexError).
 * @date 2026-11-25
 * @copyright Copyright (c) 2026
 */
%module density_simulation
%include "exception.i"

%exception
{
  try
  {
    $action
  }
  catch (const std::runtime_error& e) {
    SWIG_exception(SWIG_RuntimeError, e.what());
  }
  catch (const std::logic_error& e) {
    SWIG_exception(SWIG_IndexError, e.what());
  }
  catch (const std::string s) {
    SWIG_exception(SWIG_RuntimeError, s.c_str());
  }
}

%{
#define SWIG_FILE_WITH_INIT
#include "density_simulation.h"
%}

%include "armanpy.i"

%include "basis.hpp"
%include "simulation.hpp"
%include "density_simulation.h"
