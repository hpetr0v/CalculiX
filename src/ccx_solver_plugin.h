/*     CalculiX - A 3-dimensional finite element program                 */
/*              Copyright (C) 2026 EAST ELECTRIC SRL                     */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);             */
/*                                                                       */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the     */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

/* External sparse direct solver plugin interface.

   A plugin is a shared library selected at run time with the environment
   variable CCX_SOLVER_PLUGIN=/path/to/libplugin.so. It exports one function,
   ccx_solver_plugin_get(), returning a pointer to a static ccx_solver_plugin.
   Without CCX_SOLVER_PLUGIN nothing is loaded and CalculiX behaves exactly as
   before. The plugin is used only from the PaStiX code path (SOLVER=PASTIX,
   the default when PaStiX is compiled in); every call can decline or fail,
   and PaStiX then solves the system as usual.

   Matrices are passed exactly as PaStiX receives them in pastix.c: square,
   general (full) storage, compressed sparse columns, 1-based, already scaled,
   64-bit indices. A plugin therefore needs a CalculiX build with 64-bit
   integers (CALCULIX_INT64=ON); otherwise it is not loaded.

   This header is the whole contract; it has no dependency on any solver
   library. */

#ifndef CCX_SOLVER_PLUGIN_H
#define CCX_SOLVER_PLUGIN_H

#include <stdint.h>

#define CCX_SOLVER_PLUGIN_API 1

typedef struct ccx_solver_plugin {
  int api_version;          /* must be CCX_SOLVER_PLUGIN_API */
  const char *name;         /* printed when the plugin is loaded */

  /* called once after loading; nonzero = do not use the plugin */
  int (*init)(void);

  /* Single solve A x = b (static, implicit dynamic, heat transfer, ...).
     b: in = right hand side, out = solution.
     t: out, seconds spent in [conversion, analysis, factorization, solve].
     Return 0 = solved; >0 = declined (e.g. too small), b untouched;
     <0 = failure, b untouched. In both nonzero cases PaStiX solves. */
  int (*solve)(int64_t n, const int64_t *colptr, const int64_t *rowind,
               const double *val, double *b, int nthreads, double t[4]);

  /* Factorization that is reused by many solves (eigenvalue problems,
     buckling, substructure generation, steady state dynamics, ...).
     substructure = 1 for *SUBSTRUCTURE GENERATE.
     Return 0 = factorized, later solves go to solve_factored;
     nonzero = declined or failed, PaStiX factorizes. */
  int (*factor)(int64_t n, const int64_t *colptr, const int64_t *rowind,
                const double *val, int nthreads, int substructure);

  /* Solve with the factorization from factor(). x: in = rhs, out = solution.
     Return 0 = solved; nonzero = failure, x untouched. */
  int (*solve_factored)(double *x, int nthreads);

  /* 1 while a factorization from factor() is held */
  int (*factor_active)(void);

  /* After a solve_factored failure when PaStiX can no longer refactorize the
     same matrix: copy the plugin's last (rejected) solution into x, with a
     warning, or stop the program if that solution is unusable. */
  void (*take_last)(double *x);

  /* free the factorization from factor() */
  void (*release)(void);
} ccx_solver_plugin;

typedef const ccx_solver_plugin *(*ccx_solver_plugin_get_t)(void);

/* in CalculiX: NULL when no plugin is selected or loading failed */
const ccx_solver_plugin *ccx_plugin_get(void);
void *ccx_plugin_find_extension(const char *name);

/* in CalculiX: linstatic marks the next factorization as *SUBSTRUCTURE GENERATE;
   the solver interface reads and clears the mark */
void ccx_plugin_substructure_next(void);
int ccx_plugin_substructure_take(void);

#endif
