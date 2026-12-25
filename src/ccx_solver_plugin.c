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

/* Loader for an external sparse direct solver plugin, see ccx_solver_plugin.h */

#include <stdio.h>
#include <stdlib.h>
#include "CalculiX.h"
#include "ccx_solver_plugin.h"

#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

static int plugin_tried = 0;
static int substructure_next = 0;

void ccx_plugin_substructure_next(void){ substructure_next = 1; }
int ccx_plugin_substructure_take(void){ int s = substructure_next; substructure_next = 0; return s; }

static const ccx_solver_plugin *plugin = NULL;
#ifndef _WIN32
static void *plugin_handle = NULL;
#endif

const ccx_solver_plugin *ccx_plugin_get(void){
  if(plugin_tried) return plugin;
  plugin_tried = 1;

  const char *path = getenv("CCX_SOLVER_PLUGIN");
  if(path == NULL || *path == '\0') return NULL;

  if(sizeof(ITG) != 8){
    printf(" *WARNING: CCX_SOLVER_PLUGIN needs a build with 64-bit integers;\n");
    printf("  the plugin %s is not used\n\n", path);
    return NULL;
  }

  ccx_solver_plugin_get_t get = NULL;
#ifdef _WIN32
  HMODULE h = LoadLibraryA(path);
  if(h == NULL){
    printf(" *WARNING: cannot load solver plugin %s (error %lu)\n\n", path, (unsigned long)GetLastError());
    return NULL;
  }
  get = (ccx_solver_plugin_get_t)(void(*)(void))GetProcAddress(h, "ccx_solver_plugin_get");
#else
  void *h = dlopen(path, RTLD_NOW | RTLD_LOCAL);
  if(h == NULL){
    printf(" *WARNING: cannot load solver plugin %s:\n  %s\n\n", path, dlerror());
    return NULL;
  }
  *(void **)(&get) = dlsym(h, "ccx_solver_plugin_get");
#endif
  if(get == NULL){
    printf(" *WARNING: %s does not export ccx_solver_plugin_get; plugin not used\n\n", path);
    return NULL;
  }

  const ccx_solver_plugin *p = get();
  if(p == NULL || p->api_version != CCX_SOLVER_PLUGIN_API){
    printf(" *WARNING: solver plugin %s has interface version %d, expected %d; plugin not used\n\n",
           path, p ? p->api_version : -1, CCX_SOLVER_PLUGIN_API);
    return NULL;
  }
  if(p->init != NULL && p->init() != 0){
    printf(" *WARNING: solver plugin %s could not be initialized; plugin not used\n\n", path);
    return NULL;
  }
  printf(" Using solver plugin %s (%s)\n\n", p->name ? p->name : "unnamed", path);
  plugin = p;
#ifndef _WIN32
  plugin_handle = h;
#endif
  return plugin;
}

void *ccx_plugin_find_extension(const char *name){
#ifndef _WIN32
  if(sizeof(ITG)==8){
    if(!ccx_plugin_get()) return NULL;
  }else if(!plugin_handle){
    /* The device extension is width-independent. Keep the host ABI disabled
       for INT32 callers, including when a device attempt falls back. */
    static int tried=0;
    const char *path=getenv("CCX_SOLVER_PLUGIN");
    if(tried || !path || !*path) return NULL;
    tried=1;
    void *handle=dlopen(path,RTLD_NOW|RTLD_LOCAL);
    if(!handle) return NULL;
    ccx_solver_plugin_get_t get=NULL;
    *(void **)(&get)=dlsym(handle,"ccx_solver_plugin_get");
    const ccx_solver_plugin *candidate=get?get():NULL;
    if(!candidate || !dlsym(handle,name) ||
       candidate->api_version!=CCX_SOLVER_PLUGIN_API ||
       (candidate->init && candidate->init()!=0)){
      dlclose(handle);
      return NULL;
    }
    plugin_handle=handle;
  }
  return dlsym(plugin_handle,name);
#else
  (void)name;
  return NULL;
#endif
}
