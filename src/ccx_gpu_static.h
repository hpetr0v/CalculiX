#ifndef CCX_GPU_STATIC_H
#define CCX_GPU_STATIC_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define CCX_GPU_STATIC_ABI 3u

/* Borrowed CalculiX arrays. All integer arrays use integer_bytes. The
 * callback returns natural gradients for a bulk element on dimension 3,
 * or shape values for a face on dimension 2. */
typedef struct {
  uint32_t abi, integer_bytes, nonlinear, contact;
  uint64_t nodes, elements, bulk_elements, connectivity_count, equations, off_diagonal;
  uint64_t materials, material_constants, material_temperatures, integration_points;
  uint64_t contact_points, mpcs, mpc_capacity, dofs_per_node, properties_per_element;
  double contact_scale;
  const void *connectivity, *element_offsets, *element_materials, *material_types;
  const void *active_dofs, *column_offsets, *row_indices, *mpc_heads, *mpc_links;
  const char *element_types;
  const double *coordinates, *displacements, *stresses, *material_data, *mpc_coefficients;
  const double *slave_points, *master_points, *spring_area;
  const double *rhs;
  double *solution;
  uint64_t pattern_generation;
  uint32_t host_threads;
  void **session;
  int (*shape)(int dimension, int nodes, const double *natural, double *result);
  void *device_solver_query;
  const void *device_graph;
} ccx_gpu_static_input;

typedef int (*ccx_gpu_static_solve_t)(const ccx_gpu_static_input *);
typedef struct {
  uint32_t integer_bytes;
  uint64_t rows, physical_dofs, elements, mpcs, dofs_per_node, mpc_capacity;
  const uint64_t *offsets, *dofs;
  const void *active, *heads, *links;
  void *host_offsets, *host_counts;
  void **host_rows;
  uint64_t entries;
  void *device_solver_query;
} ccx_graph_request;

int ccx_gpu_try_graph(ccx_graph_request *, void **);
void ccx_gpu_finish_graph(void **, void *);
void ccx_gpu_require_host_graph(const void *, uint64_t, void *, void *, void **);
int ccx_gpu_try_static(ccx_gpu_static_input *);
void ccx_gpu_finish_static(void **session);

#ifdef __cplusplus
}
#endif
#endif
