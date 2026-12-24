/*     CalculiX - A 3-dimensional finite element program                 */
/*              Copyright (C) 1998-2015 Guido Dhondt                     */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);    */
/*                    */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */ 
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

#include <stdio.h> 
#include <math.h> 
#include <stdlib.h>
#include <time.h>
#include <stdint.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "CalculiX.h"

/* Private buffers bypass the allocation log, whose initialization is serial. */
static void *contact_buffer(void *buffer,size_t count,size_t item_size)
{
  if(count<=SIZE_MAX/item_size){
    void *result=realloc(buffer,count*item_size);
    if(result!=NULL) return result;
  }
  fprintf(stderr," *ERROR in precontact: cannot allocate integration workspace\n");
  exit(16);
}

#ifdef _OPENMP
/* Grow in points, with three doubles per integration point. */
static double *reserve_points(double *points,size_t *capacity,size_t need)
{
  if(need<=*capacity) return points;
  size_t grown=*capacity+*capacity/2;
  *capacity=grown>need ? grown : need;
  return contact_buffer(points,*capacity,3*sizeof(double));
}
#endif

void precontact(ITG *ncont, ITG *ntie, char *tieset, ITG *nset, char *set,
		ITG *istartset, ITG *iendset, ITG *ialset, ITG *itietri,
		char *lakon, ITG *ipkon, ITG *kon, ITG *koncont, ITG *ne,
		double *cg, double *straight, double *co,double *vold,
		ITG *istep,ITG *iinc,ITG *iit,ITG *itiefac,
		ITG *islavsurf, ITG *islavnode, ITG *imastnode,
		ITG *nslavnode, ITG *nmastnode,ITG *imastop,ITG *mi,
		ITG *ipe, ITG *ime,double *tietol,
		ITG *nintpoint,double **pslavsurfp,double *xmastnor,double *cs,
		ITG *mcs,ITG *ics,double *clearini,ITG *nslavs){

  /* authors: S. Rakotonanahary, S. Sitzmann and J. Hokkanen */

  ITG i,j,ntrimax,*nx=NULL,*ny=NULL,*nz=NULL,im,
    l,nstart,kflag,ntri,ii;
    
  double *xo=NULL,*yo=NULL,*zo=NULL,*x=NULL,*y=NULL,*z=NULL,
    *pslavsurf=NULL,*clearslavnode=NULL;
    
  ITG *serial_scratch=NULL;
#ifdef _OPENMP
  enum {face_batch=8};
  int threads=getenv("OMP_NUM_THREADS") ? omp_get_max_threads() : 1;
  size_t capacity=66;
#endif

  pslavsurf=*pslavsurfp;
    
  /* update the location of the center of gravity of 
     the master triangles and the coefficients of their
     bounding planes */
    
  DMEMSET(xmastnor,0,3*nmastnode[*ntie],0.);
    
  FORTRAN(updatecontpen,(koncont,ncont,co,vold,
			 cg,straight,mi,imastnode,nmastnode,xmastnor,
			 ntie,tieset,nset,set,istartset,
			 iendset,ialset,ipkon,lakon,kon,cs,mcs,ics));
    
  /* determining the size of the auxiliary fields 
     (needed for the master triangle search for any
     given location on the slave faces */	
    
  ntrimax=0;	
  for(i=0;i<*ntie;i++){	    
    if(itietri[2*i+1]-itietri[2*i]+1>ntrimax)		
      ntrimax=itietri[2*i+1]-itietri[2*i]+1;  	
  }
    
  /* only at the start of a new step */
    
  if ((*istep==1)&&(*iinc==1)&&(*iit<=0)){	    
    NNEW(xo,double,ntrimax);	    
    NNEW(yo,double,ntrimax);	    
    NNEW(zo,double,ntrimax);	    
    NNEW(x,double,ntrimax);	    
    NNEW(y,double,ntrimax);	    
    NNEW(z,double,ntrimax);	   
    NNEW(nx,ITG,ntrimax);	   
    NNEW(ny,ITG,ntrimax);	    
    NNEW(nz,ITG,ntrimax);

    NNEW(clearslavnode,double,3**nslavs);
	    
    FORTRAN(adjustcontactnodes,(tieset,ntie,itietri,cg,straight,
				co,vold,xo,yo,zo,x,y,z,nx,ny,nz,istep,iinc,iit,
				mi,imastop,nslavnode,islavnode,set,nset,istartset,
				iendset,ialset,tietol,clearini,clearslavnode,itiefac,
				ipkon,kon,lakon,islavsurf));
	    
    SFREE(clearslavnode);
    SFREE(xo);SFREE(yo);SFREE(zo);SFREE(x);SFREE(y);SFREE(z);SFREE(nx);	    
    SFREE(ny);SFREE(nz);	    
  }
    
  NNEW(xo,double,ntrimax);	
  NNEW(yo,double,ntrimax);	
  NNEW(zo,double,ntrimax);	
  NNEW(x,double,ntrimax);	
  NNEW(y,double,ntrimax);	
  NNEW(z,double,ntrimax);	
  NNEW(nx,ITG,ntrimax);	
  NNEW(ny,ITG,ntrimax);	
  NNEW(nz,ITG,ntrimax);
    
  /* Calculating the location of the matched slave/master
     integration points */
    
  RENEW(pslavsurf,double,198);
    
  /* pointer of islavsurf into field pslavsurf and
     pmastsurf */
    
  islavsurf[1]=0;	
    
  /* loop over all ties */
    
  for(i=0;i<*ntie;i++){
    ii=i+1;	   
	
    /* only active contact ties are treated */
	
    if(tieset[i*(81*3)+80]=='C'){		
      nstart=itietri[2*i]-1;		
      ntri=itietri[2*i+1]-nstart;		
      if(ntri<=0){
        for(l=itiefac[2*i];l<=itiefac[2*i+1];l++){
          islavsurf[2*l-1]=*nintpoint;
          islavsurf[2*l+1]=*nintpoint;
        }
        continue;
      }
      for(j=0;j<ntri;j++){		    
	xo[j]=cg[(nstart+j)*3];		    
	x[j]=xo[j];		   
	nx[j]=j+1;		    
	yo[j]=cg[(nstart+j)*3+1];		    
	y[j]=yo[j];		    
	ny[j]=j+1;		    
	zo[j]=cg[(nstart+j)*3+2];		    
	z[j]=zo[j];		    
	nz[j]=j+1;		
      }
      kflag=2;		
      FORTRAN(dsort,(x,nx,&ntri,&kflag));		
      FORTRAN(dsort,(y,ny,&ntri,&kflag));		
      FORTRAN(dsort,(z,nz,&ntri,&kflag));	
	    
      /* loop over all slave faces belonging to the tie */
	    
#ifdef _OPENMP
      ITG first=itiefac[2*i],last=itiefac[2*i+1];
      ITG faces=last-first+1;
      ITG batches=faces>0 ? (faces-1)/face_batch+1 : 0;
      if(threads>1 && batches>1){
        int workers=batches<threads ? (int)batches : threads;
        /* Each clipped polygon has at most 13 vertices and produces
           seven points per fan triangle. There are at most as many
           master polygons as search triangles in this tie. */
        size_t face_capacity=(size_t)ntri*13*7;

#pragma omp parallel num_threads(workers)
        {
          size_t local_capacity=0;
          double *points=NULL;
          /* Every covered face owns a search triangle and each
             triangle accounts for at most three active edges. */
          ITG *scratch=contact_buffer(NULL,(size_t)ntri,7*sizeof(ITG));
          ITG *covered=scratch+(size_t)ntri*6;
          ITG offsets[2*(face_batch+1)];

#pragma omp for ordered schedule(dynamic,1)
          for(ITG batch=0;batch<batches;batch++){
            ITG start=first+face_batch*batch;
            ITG count=last-start+1;
            if(count>face_batch) count=face_batch;
            ITG used=0;
            /* An unavailable last slave element leaves its end offset
               untouched in the serial path. */
            offsets[2*count+1]=-1;
            for(ITG face=1;face<=count;face++){
              offsets[2*face-2]=islavsurf[2*(start+face-2)];
              points=reserve_points(points,&local_capacity,
                                    (size_t)used+face_capacity);
              FORTRAN(slavintpoints,(ntie,itietri,ipkon,kon,
                       lakon,straight,&used,koncont,co,vold,
                       xo,yo,zo,x,y,z,nx,ny,nz,offsets,imastop,
                       mi,ipe,ime,points,&ii,&face,&ntri,
                       scratch,covered));
            }

#pragma omp ordered
            {
              ITG base=*nintpoint;
              pslavsurf=reserve_points(pslavsurf,&capacity,
                                       (size_t)base+used);
              memcpy(pslavsurf+3*(size_t)base,points,
                     3*(size_t)used*sizeof(double));
              for(ITG face=0;face<count;face++)
                islavsurf[2*(start+face)-1]=base+offsets[2*face+1];
              if(offsets[2*count+1]>=0)
                islavsurf[2*(start+count)-1]=base+offsets[2*count+1];
              *nintpoint+=used;
            }
          }
          free(points);
          free(scratch);
        }
        continue;
      }
#endif
      if(serial_scratch==NULL && itiefac[2*i]<=itiefac[2*i+1])
        serial_scratch=contact_buffer(NULL,(size_t)*ncont,9*sizeof(ITG));

      for(l=itiefac[2*i];l<=itiefac[2*i+1];l++){
	RENEW(pslavsurf,double,3*(*nintpoint+ntri*66));
#ifdef _OPENMP
        capacity=(size_t)*nintpoint+(size_t)ntri*66;
#endif
	FORTRAN(slavintpoints,(ntie,itietri,ipkon,kon,
			       lakon,straight,nintpoint,koncont,co,vold,
			       xo,yo,zo,x,y,z,nx,ny,nz,islavsurf,imastop,
			       mi,ipe,ime,pslavsurf,&ii,&l,&ntri,
                               serial_scratch,serial_scratch+(size_t)*ncont*6));
      }
    }else if(tieset[i*(81*3)+80]=='-'){
      for(l=itiefac[2*i];l<=itiefac[2*i+1];l++){
	islavsurf[2*l+1]=islavsurf[2*l-1];
      }
    }	
  }
  SFREE(xo);SFREE(yo);SFREE(zo);SFREE(x);SFREE(y);SFREE(z);SFREE(nx);	    
  SFREE(ny);SFREE(nz);
    
  free(serial_scratch);
  *pslavsurfp=pslavsurf;
    
  return;
}
