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

#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <pthread.h>
#include "mastructpairs.h"

#define min(a,b) ((a) <= (b) ? (a) : (b))
#define max(a,b) ((a) >= (b) ? (a) : (b))

void mastructmatrix(ITG *ipompc,ITG *nodempc,ITG *nmpc,ITG *nactdof,
                    ITG *neq,ITG *nmethod,ITG *iperturb,ITG *mi,
                    MastructPairs *pairs,ITG *node1,ITG *k,ITG *node2,
                    ITG *m,ITG *icalcnactdof){

  /* determines the structure of the thermo-mechanical matrices;
     (i.e. the location of the nonzeros */

  ITG id,index,jdof1,jdof2,idof1,idof2,mpc1,mpc2,id1,id2,ist1,ist2,
    index1,index2,ist,icolumn,mt=mi[1]+1;

  /* caveat: k and m take values 1..3 for dof in x,y,z
     (FORTRAN convention) */

  if(*icalcnactdof==1){
    nactdof[mt*(*node1-1)+(*k)]=1;
    nactdof[mt*(*node2-1)+(*m)]=1;
    return;
  }
  
  jdof1=nactdof[mt*(*node1-1)+(*k)];
  jdof2=nactdof[mt*(*node2-1)+(*m)];

  //  printf("%d,%d,%d,%d,%d,%d\n",*node1,*k,*node2,*m,jdof1,jdof2);
  
  /* check whether one of the DOF belongs to a SPC or MPC */
	  
  if((jdof1>0)&&(jdof2>0)){
    mastruct_pair(pairs,jdof1,jdof2);
  }
  else if((jdof1>0)||(jdof2>0)){
	    
    /* idof1: genuine DOF
       idof2: nominal DOF of the SPC/MPC */
	    
    if(jdof1<=0){
      idof1=jdof2;
      idof2=jdof1;}
    else{
      idof1=jdof1;
      idof2=jdof2;}
	    
    if(*nmpc>0){
	      
      if(idof2!=2*(idof2/2)){
		
	/* regular DOF / MPC */
		
	id=(-idof2+1)/2;
	ist=ipompc[id-1];
	index=nodempc[3*ist-1];
	if(index==0) return;
	while(1){
	  idof2=nactdof[mt*(nodempc[3*index-3]-1)+nodempc[3*index-2]];
	  if(idof2>0){
	    mastruct_pair(pairs,idof1,idof2);
	  }
	  index=nodempc[3*index-1];
	  if(index==0) break;
	}
	return;
      }
    }

    /* regular DOF/SPC */

    /* boundary stiffness coefficients (for frequency
       and modal dynamic calculations) : x-elements
       on the right of the vertical line */

    //               |x x x
    //        x      |x x x
    //        x x    |x x x
    //        x x x  |x x x

    if((*nmethod==2)||((*nmethod==4)&&(*iperturb<=1))||((*nmethod>=5)&&(*nmethod<=7))){
      icolumn=neq[1]-idof2/2;
      mastruct_append(pairs,idof1,icolumn-1);
    }
  }
	  
  else{
    idof1=jdof1;
    idof2=jdof2;
    mpc1=0;
    mpc2=0;
    if(*nmpc>0){
      if(idof1!=2*(idof1/2)) mpc1=1;
      if(idof2!=2*(idof2/2)) mpc2=1;
    }
    if((mpc1==1)&&(mpc2==1)){
      id1=(-idof1+1)/2;
      id2=(-idof2+1)/2;
      if(id1==id2){
		
	/* MPC id1 / MPC id1 */
		
	ist=ipompc[id1-1];
	index1=nodempc[3*ist-1];
	if(index1==0) return;
	while(1){
	  idof1=nactdof[mt*(nodempc[3*index1-3]-1)+nodempc[3*index1-2]];
	  index2=index1;
	  while(1){
	    idof2=nactdof[mt*(nodempc[3*index2-3]-1)+nodempc[3*index2-2]];
	    if((idof1>0)&&(idof2>0)){
	      mastruct_pair(pairs,idof1,idof2);}
	    index2=nodempc[3*index2-1];
	    if(index2==0) break;
	  }
	  index1=nodempc[3*index1-1];
	  if(index1==0) break;
	}
      }
	      
      else{
		
	/* MPC id1 /MPC id2 */
		
	ist1=ipompc[id1-1];
	index1=nodempc[3*ist1-1];
	if(index1==0) return;
	while(1){
	  idof1=nactdof[mt*(nodempc[3*index1-3]-1)+nodempc[3*index1-2]];
	  ist2=ipompc[id2-1];
	  index2=nodempc[3*ist2-1];
	  if(index2==0){
	    index1=nodempc[3*index1-1];
	    if(index1==0){break;}
	    else{return;}
	  }
	  while(1){
	    idof2=nactdof[mt*(nodempc[3*index2-3]-1)+nodempc[3*index2-2]];
	    if((idof1>0)&&(idof2>0)){
	      mastruct_pair(pairs,idof1,idof2);}
	    index2=nodempc[3*index2-1];
	    if(index2==0) break;
	  }
	  index1=nodempc[3*index1-1];
	  if(index1==0) break;
	}
      }
    }
  }
  
  
  return;
}
