/* Optional GPU static assembly bridge. The host solver remains the fallback. */
#include "CalculiX.h"
#include "ccx_solver_plugin.h"
#include "ccx_gpu_static.h"
#include <stdlib.h>
#include <string.h>
#ifndef _WIN32
#include <dlfcn.h>
static void (*release_static)(void **)=NULL;
static void *load_assembly(void)
{
  static void *handle=NULL;
  static int tried=0;
  if(!tried){
    const char *library=getenv("CCX_GPU_ASSEMBLY_LIBRARY");
    tried=1;
    if(library && *library) handle=dlopen(library,RTLD_NOW|RTLD_LOCAL);
  }
  return handle;
}
#endif

#ifndef _WIN32
static int gpu_shape(int dimension, int nodes, const double *natural, double *result)
{
  double xyz[24]={0.}, shp[56], xsj[3], xs[21];
  double xi=natural[0], eta=natural[1], zeta=dimension==3?natural[2]:0.;
  ITG flag=dimension==3?2:1;
  int i,j;

  if(dimension==3){
    double scale=1.;
    if(nodes==4){
      FORTRAN(shape4tet,(&xi,&eta,&zeta,xyz,xsj,shp,&flag));
    }else if(nodes==8){
      FORTRAN(shape8h,(&xi,&eta,&zeta,xyz,xsj,shp,&flag));
      /* shape8h's flag-2 path leaves natural derivatives scaled by eight. */
      scale=0.125;
    }else return 1;
    for(i=0;i<nodes;++i) for(j=0;j<3;++j) result[3*i+j]=scale*shp[4*i+j];
  }else if(dimension==2){
    switch(nodes){
      case 3: FORTRAN(shape3tri,(&xi,&eta,xyz,xsj,xs,shp,&flag)); break;
      case 4: FORTRAN(shape4q,(&xi,&eta,xyz,xsj,xs,shp,&flag)); break;
      case 6: FORTRAN(shape6tri,(&xi,&eta,xyz,xsj,xs,shp,&flag)); break;
      case 8: FORTRAN(shape8q,(&xi,&eta,xyz,xsj,xs,shp,&flag)); break;
      default: return 1;
    }
    for(i=0;i<nodes;++i) result[i]=shp[7*i+3];
  }else return 1;
  return 0;
}
#endif

int ccx_gpu_try_static(ccx_gpu_static_input *input)
{
#ifndef _WIN32
  static ccx_gpu_static_solve_t solve=NULL;
  if(!solve){
    void *handle=load_assembly();
    if(handle){
      *(void **)(&solve)=dlsym(handle,"ccx_gpu_static_solve");
      *(void **)(&release_static)=dlsym(handle,"ccx_gpu_static_release");
      if(!release_static) solve=NULL;
    }
  }
  if(solve){
    input->abi=input->device_graph ? CCX_GPU_STATIC_ABI : 2u;
    input->integer_bytes=sizeof(ITG);
    input->shape=gpu_shape;
    input->device_solver_query=ccx_plugin_find_extension("ccx_device_solver_get");
    if(input->device_solver_query) return solve(input);
  }
#else
  (void)input;
#endif
  return 1;
}

void ccx_gpu_finish_static(void **session)
{
#ifndef _WIN32
  if(release_static && *session) release_static(session);
#else
  (void)session;
#endif
}


int ccx_gpu_try_graph(ccx_graph_request *input, void **graph)
{
#ifndef _WIN32
  void *handle=load_assembly();
  int (*build)(ccx_graph_request *,void **)=NULL;
  if(handle){
    input->device_solver_query=ccx_plugin_find_extension("ccx_device_solver_get");
    *(void **)(&build)=dlsym(handle,"ccx_gpu_static_build_graph_deferred");
    if(!build) *(void **)(&build)=dlsym(handle,"ccx_gpu_static_build_graph");
    if(build && input->device_solver_query) return build(input,graph);
  }
#else
  (void)input;(void)graph;
#endif
  return 1;
}

void ccx_gpu_finish_graph(void **graph, void *session)
{
#ifndef _WIN32
  if(*graph){
    void (*release)(void **,void *)=NULL;
    *(void **)(&release)=dlsym(load_assembly(),"ccx_gpu_static_release_graph");
    if(release) release(graph,session);
  }
#else
  (void)graph;(void)session;
#endif
}


void ccx_gpu_require_host_graph(const void *graph, uint64_t rows,
                                void *jq, void *icol, void **irow)
{
#ifndef _WIN32
  if(graph && !*irow){
    int (*materialize)(ccx_graph_request *,const void *)=NULL;
    *(void **)(&materialize)=dlsym(load_assembly(),"ccx_gpu_static_materialize_graph");
    ccx_graph_request request={.integer_bytes=sizeof(ITG),.rows=rows,
      .host_offsets=jq,.host_counts=icol,.host_rows=irow};
    if(materialize && !materialize(&request,graph)) return;
    printf(" *ERROR: could not recover the host sparse matrix structure\n");
    FORTRAN(stop,());
  }
#else
  (void)graph;(void)rows;(void)jq;(void)icol;(void)irow;
#endif
}
