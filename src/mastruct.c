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
#include <limits.h>
#include <stdint.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <pthread.h>
#include "mastructpairs.h"
#include "ccx_gpu_static.h"
#include <inttypes.h>

#define min(a,b) ((a) <= (b) ? (a) : (b))
#define max(a,b) ((a) >= (b) ? (a) : (b))

static ITG ncolumns1,*irow1,*mast11,*jq1,kflag1,num_cpus;

#ifdef INTSIZE64
#define MASTRUCT_ITG_MAX LLONG_MAX
#else
#define MASTRUCT_ITG_MAX INT_MAX
#endif

static void mastruct_overflow(void){
  fprintf(stderr," *ERROR in mastruct: matrix structure exceeds index capacity\n");
  exit(16);
}

static ITG mastruct_entry_limit(void){
  /* jq stores a one-based end pointer, including for the final column. */
  return min((uintmax_t)MASTRUCT_ITG_MAX-1,SIZE_MAX/sizeof(ITG));
}

static ITG *mastruct_resize(ITG *buffer,ITG count){
  RENEW(buffer,ITG,(size_t)count);
  if(count>0 && buffer==NULL){
    fprintf(stderr," *ERROR in mastruct: cannot allocate matrix structure\n");
    exit(16);
  }
  return buffer;
}

void mastruct_grow_pairs(MastructPairs *pairs){
  ITG limit=mastruct_entry_limit();
  if(pairs->capacity==limit) mastruct_overflow();

  ITG extra=max(1,pairs->capacity/10);
  ITG capacity=pairs->capacity+min(extra,limit-pairs->capacity);
  pairs->rows=mastruct_resize(pairs->rows,capacity);
  pairs->columns=mastruct_resize(pairs->columns,capacity);
  pairs->capacity=capacity;
}

/* Return -1 for a substructure, zero for an ignored element. */
static int mechanical_element(const char *label, const ITG *kon, ITG index,
                              ITG mortar, ITG *nope, ITG *ndof){
  *ndof=3;
  if(label[0]=='U'){
    if(label[1]!='1' && strncmp(label+1,"S45",3) && strncmp(label+1,"S3",2))
      return -1;
    *ndof=label[6]; *nope=label[7];
  }else if(!strncmp(label+3,"8I",2)) *nope=11;
  else if(!strncmp(label+3,"20",2)) *nope=20;
  else if(label[3]=='8') *nope=8;
  else if(!strncmp(label+3,"10",2)) *nope=10;
  else if(label[3]=='4') *nope=4;
  else if(!strncmp(label+3,"15",2)) *nope=15;
  else if(label[3]=='6') *nope=6;
  else if(label[0]=='E'){
    *nope=(label[6]=='C' && mortar==1) ? kon[index-1] :
      (label[7]>='0' && label[7]<='9' ? label[7]-'0'+1 : 1);
  }else return 0;
  return 1;
}

static int build_device_graph(ITG nk, ITG *kon, ITG *ipkon, const char *lakon,
                              ITG ne, ITG mt, ITG mortar, ITG *active, ITG *heads,
                              ITG *links, ITG nmpc, ITG mpc_capacity, ITG rows, ITG *jq, ITG *icol,
                              ITG **irow, ITG *nzs, void **graph){
  if(ne<0 || (uintmax_t)ne>=SIZE_MAX/sizeof(uint64_t)) return 0;
  uint64_t *offsets=malloc(((size_t)ne+1)*sizeof(*offsets)), *dofs=NULL;
  if(!offsets) return 0;
  size_t used=0, elements=0;
  ITG previous=-1, previous_size=0;
  for(ITG e=0;e<ne;e++){
    const ITG index=ipkon[e];
    const char *label=lakon+8*e;
    if(index<0 || label[0]=='F') continue;
    ITG count, components;
    int kind=mechanical_element(label,kon,index,mortar,&count,&components);
    if(!kind) continue;
    if(kind<0 || components<1 || components>=mt || count<1 ||
       (uintmax_t)count>(SIZE_MAX/sizeof(*dofs)-used)/(size_t)components)
      goto fallback;
    if(label[0]=='E' && label[6]=='C' && mortar==1){
      if(previous>=0 && count==previous_size &&
         !memcmp(kon+index,kon+previous,(size_t)count*sizeof(*kon))) continue;
      previous=index;
      previous_size=count;
    }
    offsets[elements++]=used;
    used+=(size_t)count*components;
  }
  offsets[elements]=used;
  if(used && !(dofs=malloc(used*sizeof(*dofs)))) goto fallback;
  used=0;
  previous=-1;
  for(ITG e=0;e<ne;e++){
    const ITG index=ipkon[e];
    const char *label=lakon+8*e;
    if(index<0 || label[0]=='F') continue;
    ITG count, components;
    if(!mechanical_element(label,kon,index,mortar,&count,&components)) continue;
    if(label[0]=='E' && label[6]=='C' && mortar==1){
      if(previous>=0 && count==previous_size &&
         !memcmp(kon+index,kon+previous,(size_t)count*sizeof(*kon))) continue;
      previous=index;
      previous_size=count;
    }
    for(ITG j=0;j<count;j++){
      ITG node=kon[index+j];
      if(node<1 || node>nk) goto fallback;
      for(ITG k=1;k<=components;k++) dofs[used++]=(uint64_t)mt*(node-1)+k;
    }
  }
  void *host_rows=NULL;
  ccx_graph_request request={sizeof(ITG),rows,(uint64_t)nk*mt,elements,nmpc,mt,mpc_capacity,
    offsets,dofs,active,heads,links,jq,icol,&host_rows,0,NULL};
  int status=ccx_gpu_try_graph(&request,graph);
  if(status){
    if(getenv("CCX_GPU_ASSEMBLY_VERBOSE"))
      printf(" GPU structure declined (%d); using host structure\n",status);
    goto fallback;
  }
  printf(" GPU structure: %" ITGFORMAT " equations, %" PRIu64 " lower entries\n",
         rows,request.entries);
  SFREE(*irow);
  *irow=host_rows;
  nzs[0]=nzs[1]=nzs[2]=(ITG)request.entries;
  free(dofs);free(offsets);
  return 1;

fallback:
  free(dofs);free(offsets);
  return 0;
}

void mastruct(ITG *nk, ITG *kon, ITG *ipkon, char *lakon, ITG *ne,
	      ITG *nodeboun, ITG *ndirboun, ITG *nboun, ITG *ipompc,
	      ITG *nodempc, ITG *nmpc, ITG *nactdof, ITG *icol,
	      ITG *jq, ITG **mast1p, ITG **irowp, ITG *isolver, ITG *neq,
	      ITG *ikmpc, ITG *ilmpc,ITG *ipointer, ITG *nzs, 
              ITG *nmethod,ITG *ithermal, ITG *ikboun, ITG *ilboun, 
              ITG *iperturb, ITG *mi, ITG *mortar, char *typeboun,
              char *labmpc, ITG *iit, ITG *icascade,ITG *network,
              ITG *iexpl,ITG *ielmat,char *matname, void **device_graph, ITG mpc_capacity){

  /* determines the structure of the thermo-mechanical matrices;
     (i.e. the location of the nonzeros */

  char lakonl[2]=" \0";

  ITG i,j,k,l,jj,ll,id,index,jdof1,jdof2,idof1,idof2,mpc1,mpc2,id1,id2,
    ist1,ist2,node1,node2,nmast,icalcnactdof,
    index1,index2,m,node,ist,kflag,indexe,nope,
    *irow=NULL,icolumn,mt,nopeold=0,
    indexeold,identical,jstart,iatleastonenonzero,idof,ndof,*ithread=NULL;

  /* variables for multithreading procedure */

  ITG sys_cpus;
  char *env,*envloc,*envsys;
      
  num_cpus=0;
  sys_cpus=0;
  
  /* explicit user declaration prevails */
  
  envsys=getenv("NUMBER_OF_CPUS");
  if(envsys){
    sys_cpus=atoi(envsys);
    if(sys_cpus<0) sys_cpus=0;
  }
  
  /* automatic detection of available number of processors */
  
  if(sys_cpus==0){
    sys_cpus = getSystemCPUs();
    if(sys_cpus<1) sys_cpus=1;
  }
  
  /* local declaration prevails, if strictly positive */
  
  envloc = getenv("CCX_NPROC_CFD");
  if(envloc){
    num_cpus=atoi(envloc);
    if(num_cpus<0){
      num_cpus=0;
    }else if(num_cpus>sys_cpus){
      num_cpus=sys_cpus;
    }
  }
  
  /* else global declaration, if any, applies */
  
  env = getenv("OMP_NUM_THREADS");
  if(num_cpus==0){
    if (env)
      num_cpus = atoi(env);
    if (num_cpus < 1) {
      num_cpus=1;
    }else if(num_cpus>sys_cpus){
      num_cpus=sys_cpus;
    }
  }

  /* the indices in the comments follow FORTRAN convention, i.e. the
     fields start with 1 */

  MastructPairs pairs={.rows=*mast1p,.counts=ipointer,.capacity=nzs[1]};
  if(mi[1]<0 || mi[1]==MASTRUCT_ITG_MAX ||
     *nboun<0 || *nboun>MASTRUCT_ITG_MAX/2 ||
     *nmpc<0 || *nmpc>MASTRUCT_ITG_MAX/2)
    mastruct_overflow();
  mt=mi[1]+1;
  if(*nk<0 || *nk>(MASTRUCT_ITG_MAX-1)/mt ||
     (uintmax_t)*nk>(SIZE_MAX/sizeof(ITG)-1)/(size_t)mt ||
     pairs.capacity<0 || pairs.capacity>mastruct_entry_limit())
    mastruct_overflow();
  irow=*irowp;

  kflag=1;

  int boundary=(*nmethod==2)||((*nmethod==4)&&(*iperturb<=1))||
    ((*nmethod>=5)&&(*nmethod<=7));

  /* determining nactdof (only at start of step or if MPC's
     changed */

  if((*iit<0)||(*icascade!=0)){

    icalcnactdof=1;

    /* initialisation of nactdof */
      
    for(i=0;i<mt**nk;++i){
      nactdof[i]=0;
    }
      
    /* determining the mechanical active degrees of freedom due to elements */

    if((*ithermal<2)||(*ithermal>=3)){
      for(i=0;i<*ne;++i){
	      
	if(ipkon[i]<0) continue;
	if(strcmp1(&lakon[8*i],"F")==0)continue;
	indexe=ipkon[i];
	if(strcmp1(&lakon[8*i],"U")==0){
	  if((strcmp1(&lakon[8*i+1],"1")==0)||
	     (strcmp1(&lakon[8*i+1],"S45")==0)||
	     (strcmp1(&lakon[8*i+1],"S3")==0)){
	  
	    /* user element
	       number of dofs: 7th entry of label
	       number of nodes: 8th entry of label */
	  
	    ndof=lakon[8*i+6];
	    nope=lakon[8*i+7];
	  }else{

	    /* substructure (superelement) 
	       only for mechanical isothermal calculations */
	  
	    mastructread(ipompc,nodempc,nmpc,nactdof,neq,nmethod,iperturb,
                       mi,&pairs,&i,ielmat,matname,&icalcnactdof);
	    continue;
	  }
	}
	/* Bernhardi start */
	else if (strcmp1(&lakon[8*i+3],"8I")==0){nope=11;ndof=3;}
	else if(strcmp1(&lakon[8*i+3],"20")==0){nope=20;ndof=3;}
	/* Bernhardi end */
	else if (strcmp1(&lakon[8*i+3],"8")==0){nope=8;ndof=3;}
	else if (strcmp1(&lakon[8*i+3],"10")==0){nope=10;ndof=3;}
	else if ((strcmp1(&lakon[8*i+3],"4")==0)||
		 (strcmp1(&lakon[8*i+2],"4")==0)){nope=4;ndof=3;}
	else if (strcmp1(&lakon[8*i+3],"15")==0){nope=15;ndof=3;}
	else if (strcmp1(&lakon[8*i+3],"6")==0){nope=6;ndof=3;}
	else if (strcmp1(&lakon[8*i],"E")==0){
	  if((strcmp1(&lakon[8*i+6],"C")==0)&&(*mortar==1)){

	    /* face-to-face contact (all nodes already belong
	       to other elements */

	    continue;
	  }else if(strcmp1(&lakon[8*i+6],"F")!=0){

	    /* node-to-face contact */

	    lakonl[0]=lakon[8*i+7];
	    nope=atoi(lakonl)+1;
	    ndof=3;
	  }else{

	    /* advection elements */

	    continue;
	  }
	}else continue;
	      
	/* displacement degrees of freedom */
	      
	for(j=0;j<nope;++j){
	  node=kon[indexe+j]-1;
	  for(k=1;k<=ndof;++k){
	    nactdof[mt*node+k]=1;
	  }
	}
      }
    }

    icalcnactdof=0;
      
    /* determining the thermal active degrees of freedom due to elements */
      
    if(*ithermal>1){
      for(i=0;i<*ne;++i){
	      
	if(ipkon[i]<0) continue;
	if(strcmp1(&lakon[8*i],"F")==0)continue;
	indexe=ipkon[i];
	if(strcmp1(&lakon[8*i+3],"20")==0)nope=20;
	else if (strcmp1(&lakon[8*i+3],"8")==0)nope=8;
	else if (strcmp1(&lakon[8*i+3],"10")==0)nope=10;
	else if (strcmp1(&lakon[8*i+3],"4")==0)nope=4;
	else if (strcmp1(&lakon[8*i+3],"15")==0)nope=15;
	else if (strcmp1(&lakon[8*i+3],"6")==0)nope=6;
	else if (strcmp1(&lakon[8*i],"E")==0){
	  if((strcmp1(&lakon[8*i+6],"C")==0)&&(*mortar==1)){
	    continue;
	  }else{
	    lakonl[0]=lakon[8*i+7];
	    nope=atoi(lakonl)+1;
	  }
	}else if ((strcmp1(&lakon[8*i],"D ")==0)||
		  ((strcmp1(&lakon[8*i],"D")==0)&&(*network==1))){
		  
	  /* check for entry or exit element */
		  
	  if((kon[indexe]==0)||(kon[indexe+2]==0)) continue;
		  
	  /* generic network element */
		  
	  for(j=0;j<3;j=j+2){
	    node=kon[indexe+j]-1;
	    nactdof[mt*node]=1;
	  }
	  continue;}
	else continue;
	      
	for(j=0;j<nope;++j){
	  node=kon[indexe+j]-1;
	  nactdof[mt*node]=1;
	}
      }
    }
      
    /* determining the active degrees of freedom due to mpc's */
      
    for(i=0;i<*nmpc;++i){

      iatleastonenonzero=0;

      index=ipompc[i]-1;
      do{
	if(nodempc[3*index+1]<4){
	  idof=mt*(nodempc[3*index]-1)+nodempc[3*index+1];
	  if(nactdof[idof]==1){
	    iatleastonenonzero=1;
	  }else{
	    nactdof[idof]=1;
	  }
	}
	index=nodempc[3*index+2];
	if(index==0) break;
	index--;
      }while(1);

      if(iatleastonenonzero==1) continue;

      /* if all dofs in the MPC were inactive, keep then inactive
	 (may e.g. belong to network elements) */

      index=ipompc[i]-1;
      do{
	if(nodempc[3*index+1]<4){
	  nactdof[mt*(nodempc[3*index]-1)+nodempc[3*index+1]]=0;
	}
	index=nodempc[3*index+2];
	if(index==0) break;
	index--;
      }while(1);

    }
      
    /* subtracting the SPC and MPC nodes */
      
    for(i=0;i<*nboun;++i){
      if(ndirboun[i]>mi[1]) continue;
      if(strcmp1(&typeboun[i],"F")==0) continue;
      nactdof[mt*(nodeboun[i]-1)+ndirboun[i]]=-2*(i+1);
    }
      
    for(i=0;i<*nmpc;++i){
      index=ipompc[i]-1;
      if(nodempc[3*index+1]>mi[1]) continue;
      nactdof[mt*(nodempc[3*index]-1)+nodempc[3*index+1]]=-2*i-1;
    }
      
    /* numbering the active degrees of freedom */
      
    neq[0]=0;
    for(i=0;i<*nk;++i){
      for(j=1;j<mt;++j){
	if(nactdof[mt*i+j]>0){
	  if((*ithermal<2)||(*ithermal>=3)){
	    ++neq[0];
	    nactdof[mt*i+j]=neq[0];
	  }
	  else{
	    nactdof[mt*i+j]=0;
	  }
	}
      }
    }
    neq[1]=neq[0];
    for(i=0;i<*nk;++i){
      if(nactdof[mt*i]>0){
	if(*ithermal>1){
	  ++neq[1];
	  nactdof[mt*i]=neq[1];
	}
	else{
	  nactdof[mt*i]=0;
	}
      }
    }
    if(boundary){
      if(*nboun>MASTRUCT_ITG_MAX-neq[1]) mastruct_overflow();
      neq[2]=neq[1]+*nboun;
    }
    else{neq[2]=neq[1];}
  }
  
  /* determining the subdiagonal nonzeros in the stiffness/mass matrix */

  ITG ncolumns=boundary ? neq[2] : neq[1];
  if(ncolumns<neq[1] || ncolumns<0 || ncolumns>mt**nk) mastruct_overflow();
  const char *gpu_structure=device_graph ? getenv("CCX_GPU_STRUCTURE") : NULL;
  if(gpu_structure && !strcmp(gpu_structure,"1") && !*device_graph &&
     (*isolver==0 || *isolver==8) && *nmethod==1 && *ithermal==0 &&
     *iexpl<=1 && *mortar>=0 && *mortar<=1 && neq[0]>0 && neq[0]==neq[1] &&
     build_device_graph(*nk,kon,ipkon,lakon,*ne,mt,*mortar,nactdof,ipompc,
                        nodempc,*nmpc,mpc_capacity,neq[0],jq,icol,&irow,nzs,device_graph))
    goto summary;
  pairs.columns=mastruct_resize(NULL,pairs.capacity);
  if(ncolumns>0) memset(ipointer,0,(size_t)ncolumns*sizeof(ITG));

  /* mechanical entries */
    
  if((*ithermal<2)||(*ithermal>=3)){

    indexeold=0;

    for(i=0;i<*ne;++i){
      
      if(ipkon[i]<0) continue;
      if(strcmp1(&lakon[8*i],"F")==0)continue;
      indexe=ipkon[i];
      int kind=mechanical_element(lakon+8*i,kon,indexe,*mortar,&nope,&ndof);
      if(kind<0){
        mastructread(ipompc,nodempc,nmpc,nactdof,neq,nmethod,iperturb,
                     mi,&pairs,&i,ielmat,matname,&icalcnactdof);
        continue;
      }
      if(!kind) continue;
      if(lakon[8*i]=='E' && lakon[8*i+6]=='C' && *mortar==1){
        if(nope==nopeold){
          identical=1;
          for(j=0;j<nope;j++){
            if(kon[indexe+j]!=kon[indexeold+j]){
              identical=0;
              break;
            }
          }
          if(identical==1)continue;
        }
        nopeold=nope;
        indexeold=indexe;
      }

      for(jj=0;jj<ndof*nope;++jj){
	
	j=jj/ndof;
	k=jj-ndof*j;
	
	node1=kon[indexe+j];
	jdof1=nactdof[mt*(node1-1)+k+1];
	
	for(ll=jj;ll<ndof*nope;++ll){
	  
	  l=ll/ndof;
	  m=ll-ndof*l;
	  
	  node2=kon[indexe+l];
	  jdof2=nactdof[mt*(node2-1)+m+1];
	  
	  /* check whether one of the DOF belongs to a SPC or MPC */
	  
	  if((jdof1>0)&&(jdof2>0)){
	    mastruct_pair(&pairs,jdof1,jdof2);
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
		if(index==0) continue;
		while(1){
		  idof2=nactdof[mt*(nodempc[3*index-3]-1)+nodempc[3*index-2]];
		  if(idof2>0){
		    mastruct_pair(&pairs,idof1,idof2);

	    /* boundary stiffness coefficients (for frequency
	       and modal dynamic calculations) : x-elements
	       on the right of the vertical line */

	    //               |x x x
	    //        x      |x x x
	    //        x x    |x x x
	    //        x x x  |x x x
		    
		  }else if(idof2==2*(idof2/2)){
		    if((*nmethod==2)||((*nmethod==4)&&(*iperturb<=1))||((*nmethod>=5)&&(*nmethod<=7))){
		      icolumn=neq[1]-idof2/2;
		      mastruct_append(&pairs,idof1,icolumn-1);
		    }
		  }
		  index=nodempc[3*index-1];
		  if(index==0) break;
		}
		continue;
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
	      mastruct_append(&pairs,idof1,icolumn-1);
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
		if(index1==0) continue;
		while(1){
		  idof1=nactdof[mt*(nodempc[3*index1-3]-1)+nodempc[3*index1-2]];
		  index2=index1;
		  while(1){
		    idof2=nactdof[mt*(nodempc[3*index2-3]-1)+nodempc[3*index2-2]];
		    if((idof1>0)&&(idof2>0)){
		      mastruct_pair(&pairs,idof1,idof2);

	    /* boundary stiffness coefficients (for frequency
	       and modal dynamic calculations) : x-elements
	       on the right of the vertical line */

	    //               |x x x
	    //        x      |x x x
	    //        x x    |x x x
	    //        x x x  |x x x
		    
		    }else if((idof1>0)&&(idof2==2*(idof2/2))){
		      if((*nmethod==2)||((*nmethod==4)&&(*iperturb<=1))||((*nmethod>=5)&&(*nmethod<=7))){
			icolumn=neq[1]-idof2/2;
			mastruct_append(&pairs,idof1,icolumn-1);
		      }
		    }else if ((idof2>0)&&(idof1==2*(idof1/2))){
		      if((*nmethod==2)||((*nmethod==4)&&(*iperturb<=1))||((*nmethod>=5)&&(*nmethod<=7))){
			icolumn=neq[1]-idof1/2;
			mastruct_append(&pairs,idof2,icolumn-1);
		      }
		    }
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
		if(index1==0) continue;
		while(1){
		  idof1=nactdof[mt*(nodempc[3*index1-3]-1)+nodempc[3*index1-2]];
		  ist2=ipompc[id2-1];
		  index2=nodempc[3*ist2-1];
		  if(index2==0){
		    index1=nodempc[3*index1-1];
		    if(index1==0){break;}
		    else{continue;}
		  }
		  while(1){
		    idof2=nactdof[mt*(nodempc[3*index2-3]-1)+nodempc[3*index2-2]];
		    if((idof1>0)&&(idof2>0)){
		      mastruct_pair(&pairs,idof1,idof2);

	    /* boundary stiffness coefficients (for frequency
	       and modal dynamic calculations) : x-elements
	       on the right of the vertical line */

	    //               |x x x
	    //        x      |x x x
	    //        x x    |x x x
	    //        x x x  |x x x
		    
		    }else if((idof1>0)&&(idof2==2*(idof2/2))){
		      if((*nmethod==2)||((*nmethod==4)&&(*iperturb<=1))||((*nmethod>=5)&&(*nmethod<=7))){
			icolumn=neq[1]-idof2/2;
			mastruct_append(&pairs,idof1,icolumn-1);
		      }
		    }else if ((idof2>0)&&(idof1==2*(idof1/2))){
		      if((*nmethod==2)||((*nmethod==4)&&(*iperturb<=1))||((*nmethod>=5)&&(*nmethod<=7))){
			icolumn=neq[1]-idof1/2;
			mastruct_append(&pairs,idof2,icolumn-1);
		      }
		    }
		    index2=nodempc[3*index2-1];
		    if(index2==0) break;
		  }
		  index1=nodempc[3*index1-1];
		  if(index1==0) break;
		}
	      }
	    }
	  }     
	}	// for(ll=jj;ll<ndof*nope;++ll){
      }     // for(jj=0;jj<ndof*nope;++jj){
    }    // for(i=0;i<*ne;++i){
  }

  /* thermal entries*/

  if(*ithermal>1){

    indexeold=0;

    for(i=0;i<*ne;++i){
      
      if(ipkon[i]<0) continue;
      if(strcmp1(&lakon[8*i],"F")==0)continue;
      indexe=ipkon[i];
      if(strcmp1(&lakon[8*i+3],"20")==0)nope=20;
      else if (strcmp1(&lakon[8*i+3],"8")==0)nope=8;
      else if (strcmp1(&lakon[8*i+3],"10")==0)nope=10;
      else if (strcmp1(&lakon[8*i+3],"4")==0)nope=4;
      else if (strcmp1(&lakon[8*i+3],"15")==0)nope=15;
      else if (strcmp1(&lakon[8*i+3],"6")==0)nope=6;
      else if (strcmp1(&lakon[8*i],"E")==0){
	if((strcmp1(&lakon[8*i+6],"C")==0)&&(*mortar==1)){
	  nope=kon[indexe-1];
	  if(nope==nopeold){
	    identical=1;
	    for(j=0;j<nope;j++){
	      if(kon[indexe+j]!=kon[indexeold+j]){
		identical=0;
		break;
	      }
	    }
	    if(identical==1)continue;
	  }
	  nopeold=nope;
	  indexeold=indexe;
	}else{
	  lakonl[0]=lakon[8*i+7];
	  nope=atoi(lakonl)+1;
	}
      }else if ((strcmp1(&lakon[8*i],"D ")==0)||
                ((strcmp1(&lakon[8*i],"D")==0)&&(*network==1))){

	/* check for entry or exit element */

	if((kon[indexe]==0)||(kon[indexe+2]==0)) continue;
	nope=3;}
      else continue;
      
      for(jj=0;jj<nope;++jj){
	
	j=jj;
	
	node1=kon[indexe+j];
	jdof1=nactdof[mt*(node1-1)];
	
	for(ll=jj;ll<nope;++ll){
	  
	  l=ll;
	  
	  node2=kon[indexe+l];
	  jdof2=nactdof[mt*(node2-1)];
	  
	  /* check whether one of the DOF belongs to a SPC or MPC */
	  
	  if((jdof1>0)&&(jdof2>0)){
	    mastruct_pair(&pairs,jdof1,jdof2);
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
		if(index==0) continue;
		while(1){
		  idof2=nactdof[mt*(nodempc[3*index-3]-1)+nodempc[3*index-2]];
		  if(idof2>0){
		    mastruct_pair(&pairs,idof1,idof2);
		  }
		  index=nodempc[3*index-1];
		  if(index==0) break;
		}
		continue;
	      }
	    }

            /* regular DOF/SPC */

            /* boundary stiffness coefficients (for frequency and
               modal dynamic calculations */

	    if((*nmethod==2)||((*nmethod==4)&&(*iperturb<=1))||((*nmethod>=5)&&(*nmethod<=7))){
	      icolumn=neq[1]-idof2/2;
	      mastruct_append(&pairs,idof1,icolumn-1);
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
		if(index1==0) continue;
		while(1){
		  idof1=nactdof[mt*(nodempc[3*index1-3]-1)+nodempc[3*index1-2]];
		  index2=index1;
		  while(1){
		    idof2=nactdof[mt*(nodempc[3*index2-3]-1)+nodempc[3*index2-2]];
		    if((idof1>0)&&(idof2>0)){
		      mastruct_pair(&pairs,idof1,idof2);}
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
		if(index1==0) continue;
		while(1){
		  idof1=nactdof[mt*(nodempc[3*index1-3]-1)+nodempc[3*index1-2]];
		  ist2=ipompc[id2-1];
		  index2=nodempc[3*ist2-1];
		  if(index2==0){
		    index1=nodempc[3*index1-1];
		    if(index1==0){break;}
		    else{continue;}
		  }
		  while(1){
		    idof2=nactdof[mt*(nodempc[3*index2-3]-1)+nodempc[3*index2-2]];
		    if((idof1>0)&&(idof2>0)){
		      mastruct_pair(&pairs,idof1,idof2);}
		    index2=nodempc[3*index2-1];
		    if(index2==0) break;
		  }
		  index1=nodempc[3*index1-1];
		  if(index1==0) break;
		}
	      }
	    }
	  }
	}
      }
    }

  }

  if(neq[1]==0){
    printf("\n *WARNING: no degrees of freedom in the model\n\n");
  }

  /*   determination of the following fields:       

       - irow: row numbers, column per column
       - icol(i)=# SUBdiagonal nonzero's in column i
       - jq(i)= location in field irow of the first SUBdiagonal
       nonzero in column i  */

  irow=mastruct_resize(irow,pairs.used);
  jq[0]=1;
  for(i=0;i<ncolumns;i++){
    jq[i+1]=jq[i]+ipointer[i];
    ipointer[i]=jq[i]-1;
  }
  /* Traverse entries backwards to reproduce head-first list order. */
  for(i=pairs.used;i>0;){
    --i;
    irow[ipointer[pairs.columns[i]]++]=pairs.rows[i];
  }
  SFREE(pairs.columns);

  /* sorting the row numbers within each column */
  
  if(ncolumns>0){
    if(ncolumns<num_cpus) num_cpus=ncolumns;

    printf(" Using up to %" ITGFORMAT " cpu(s) for setting up the structure of the matrix.\n\n", num_cpus);

    pthread_t tid[num_cpus];

    ncolumns1=ncolumns;irow1=irow;mast11=pairs.rows;jq1=jq;kflag1=kflag;

    NNEW(ithread,ITG,num_cpus);
    for(i=0; i<num_cpus; i++)  {
      ithread[i]=i;
      pthread_create(&tid[i], NULL, (void *)sortingmt, (void *)&ithread[i]);
    }
    for(i=0; i<num_cpus; i++)  pthread_join(tid[i], NULL);
    SFREE(ithread);

  }

  /* Compact regular and boundary columns together. jq[i+1] still
     marks the raw end of column i when jq[i] becomes its packed start. */

  nmast=0;
  for(i=0;i<ncolumns;i++){
    jstart=nmast+1;
    if(jq[i+1]-jq[i]>0){
      irow[nmast++]=irow[jq[i]-1];
      for(j=jq[i];j<jq[i+1]-1;j++){
	if(irow[j]==irow[nmast-1])continue;
	irow[nmast++]=irow[j];
      }
    }
    jq[i]=jstart;
  }
  jq[ncolumns]=nmast+1;

  for(i=0;i<ncolumns;i++){
    icol[i]=jq[i+1]-jq[i];
  }

  if(neq[0]==0){
    nzs[0]=0;}
  else{
    nzs[0]=jq[neq[0]]-1;}
  nzs[1]=jq[neq[1]]-1;
  nzs[2]=nmast;

summary:
  if(getenv("CCX_GPU_STRUCTURE_CHECKSUM")){
    if(device_graph && *device_graph && !irow){
      void *host_rows=NULL;
      ccx_gpu_require_host_graph(*device_graph,neq[1],jq,icol,&host_rows);
      irow=host_rows;
    }
    uint64_t hash=UINT64_C(14695981039346656037);
    for(i=0;i<mt**nk;i++) hash=(hash^(uint64_t)nactdof[i])*UINT64_C(1099511628211);
    for(i=0;i<3;i++){
      hash=(hash^(uint64_t)neq[i])*UINT64_C(1099511628211);
      hash=(hash^(uint64_t)nzs[i])*UINT64_C(1099511628211);
    }
    for(i=0;i<ncolumns;i++){
      hash=(hash^(uint64_t)icol[i])*UINT64_C(1099511628211);
      hash=(hash^(uint64_t)jq[i])*UINT64_C(1099511628211);
    }
    for(i=0;i<nzs[2];i++) hash=(hash^(uint64_t)irow[i])*UINT64_C(1099511628211);
    printf(" Matrix structure checksum: %016" PRIx64 "\n",hash);
  }
  /* summary */

  if(*iexpl<=1){
    printf(" number of equations\n");
    printf(" %" ITGFORMAT "\n",neq[1]);
    printf(" number of nonzero lower triangular matrix elements\n");
    printf(" %" ITGFORMAT "\n",nzs[1]);
    printf("\n");
  }

  *mast1p=pairs.rows;
  *irowp=irow;

  return;

}

/* sorting the row entries in each column */

void *sortingmt(ITG *i){

  ITG width=ncolumns1/num_cpus,extra=ncolumns1%num_cpus;
  ITG neqa=*i*width+min(*i,extra);
  ITG neqb=neqa+width+(*i<extra);
  ITG j,isize;

  for(j=neqa;j<neqb;++j){
    if(jq1[j+1]-jq1[j]>0){
      isize=jq1[j+1]-jq1[j];
      FORTRAN(isortii,(&irow1[jq1[j]-1],&mast11[jq1[j]-1],&isize,&kflag1));
    }
  }
  
  return NULL;
}
