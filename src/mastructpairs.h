/*     CalculiX - A 3-dimensional finite element program                 */
/*              Copyright (C) 1998-2015 Guido Dhondt                          */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);    */
/*                                                                       */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

#ifndef CCX_MASTRUCTPAIRS_H
#define CCX_MASTRUCTPAIRS_H

#include "CalculiX.h"

typedef struct {
  ITG *rows,*columns,*counts;
  ITG used,capacity;
} MastructPairs;

void mastruct_grow_pairs(MastructPairs *pairs);

static inline void mastruct_append(MastructPairs *pairs,ITG row,ITG column){
  if(pairs->used==pairs->capacity) mastruct_grow_pairs(pairs);
  pairs->rows[pairs->used]=row;
  pairs->columns[pairs->used]=column;
  ++pairs->counts[column];
  ++pairs->used;
}

/* Subdiagonal entries omit the diagonal. Boundary entries instead keep
   the explicitly supplied row and column, as in insertfreq. */
static inline void mastruct_pair(MastructPairs *pairs,ITG a,ITG b){
  if(a>b) mastruct_append(pairs,a,b-1);
  else if(b>a) mastruct_append(pairs,b,a-1);
}

void mastructread(ITG *ipompc,ITG *nodempc,ITG *nmpc,ITG *nactdof,
                  ITG *neq,ITG *nmethod,ITG *iperturb,ITG *mi,
                  MastructPairs *pairs,ITG *i,ITG *ielmat,char *matname,
                  ITG *icalcnactdof);

void mastructmatrix(ITG *ipompc,ITG *nodempc,ITG *nmpc,ITG *nactdof,
                    ITG *neq,ITG *nmethod,ITG *iperturb,ITG *mi,
                    MastructPairs *pairs,ITG *node1,ITG *k,ITG *node2,
                    ITG *m,ITG *icalcnactdof);

#endif
