/**
 * @file successive_wraps.cpp
 * @brief 递进式多精度包面示例（技术点 2.2.2 特征保持 + 精度控制）
 *
 * 【功能概述】
 *   演示如何复用底层 Delaunay 三角剖分，以递减的 alpha 值连续包面，
 *   逐步提升网格精度。累计 n 次递进包面的总时间 ≈ 直接从最小 alpha 从头做一次。
 *
 * 【核心机制】
 *   - Alpha_wrapper_3 内部维护一个 Delaunay 三角剖分
 *   - refine_triangulation(true) 复用已有三角剖分，只做增量细化
 *   - Oracle 每次重建，因为 AABB Tree 会按新 alpha 重新切分大面片
 *   - 注意：复用结果与从头做的结果不完全相同（队列排序略有差异）
 *
 * 【运行方式】
 *   successive_wraps [输入.off]
 *   - 默认输入：meshes/cube.off
 *   - 自动以 6 个递增 relative_alpha (1,50,100,150,200,250) 运行
 *   - 对比朴素方法与复用方法的总时间
 *
 * 【对应技术点】
 *   2.2.2 特征保持 - 递进式精度控制、性能优化
 */
// ========== 注意事项 ==========
// 复用模式的结果与从头做不完全一致，因为队列排序和 AABB Tree 重建策略不同
// 但质量等价，速度大幅提升

#include "output_helper.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/alpha_wrap_3.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>
#include <CGAL/Real_timer.h>

#include <iostream>
#include <string>

namespace PMP = CGAL::Polygon_mesh_processing;

using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using FT = K::FT;
using Point_3 = K::Point_3;

using Mesh = CGAL::Surface_mesh<Point_3>;

int main(int argc, char** argv)
{
  std::cout.precision(17);
  std::cerr.precision(17);

  // ========== 第一步：读取输入 ==========
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/cube.off");
  std::cout << "Reading " << filename << "..." << std::endl;

  Mesh mesh;
  if(!PMP::IO::read_polygon_mesh(filename, mesh) || is_empty(mesh) || !is_triangle_mesh(mesh))
  {
    std::cerr << "Invalid input:" << filename << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Input: " << num_vertices(mesh) << " vertices, " << num_faces(mesh) << " faces" << std::endl;

  const CGAL::Bbox_3 bbox = CGAL::Polygon_mesh_processing::bbox(mesh);
  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));

  // 递增的 relative_alpha 对应递减的实际 alpha（更精细的包面）
  const std::vector<FT> relative_alphas = { 1, 50, 100, 150, 200, 250 };
  const FT relative_offset = 600;

  // ========== 第二步：朴素方法（每次从头做）==========

  CGAL::Real_timer t;
  double total_time = 0.;

  for(std::size_t i=0; i<relative_alphas.size(); ++i)
  {
    t.reset();
    t.start();

    const double alpha = diag_length / relative_alphas[i];
    const double offset = diag_length / relative_offset;
    std::cout << ">>> [" << i << "] alpha: " << alpha << " offset: " << offset << std::endl;

    Mesh wrap;
    CGAL::alpha_wrap_3(mesh, alpha, offset, wrap);

    t.stop();
    std::cout << "  Result: " << num_vertices(wrap) << " vertices, " << num_faces(wrap) << " faces" << std::endl;
    std::cout << "  Elapsed time: " << t.time() << " s." << std::endl;

    total_time += t.time();
  }

  std::cout << "Total elapsed time (naive): " << total_time << " s.\n" << std::endl;

  // ========== 第三步：复用方法（递进细化）==========

  total_time = 0.;
  t.reset();

  using Oracle = CGAL::Alpha_wraps_3::internal::Triangle_mesh_oracle<K>;
  using Wrapper = CGAL::Alpha_wraps_3::internal::Alpha_wrapper_3<Oracle>;
  Wrapper wrapper; // 内部维护一个持续细化的 Delaunay 三角剖分

  for(std::size_t i=0; i<relative_alphas.size(); ++i)
  {
    t.reset();
    t.start();

    const double alpha = diag_length / relative_alphas[i];
    const double offset = diag_length / relative_offset;
    std::cout << ">>> [" << i << "] alpha: " << alpha << " offset: " << offset << std::endl;

    // Oracle 用当前 alpha 初始化，会在 AABB Tree 构建时切分过大面片
    // 这个切分带来的加速使得每次重建 AABB Tree 比复用旧树更快
    Oracle oracle(alpha);
    oracle.add_triangle_mesh(mesh, CGAL::parameters::default_values());
    wrapper.oracle() = oracle; // 替换 Oracle，保留三角剖分

    Mesh wrap;
    // i==0 从头做，i>0 复用上次三角剖分做增量细化
    wrapper(alpha, offset, wrap, CGAL::parameters::refine_triangulation((i != 0)));

    t.stop();
    std::cout << "  Result: " << num_vertices(wrap) << " vertices, " << num_faces(wrap) << " faces" << std::endl;
    std::cout << "  Elapsed time: " << t.time() << " s." << std::endl;

    total_time += t.time();
  }

  std::cout << "Total elapsed time (successive): " << total_time << " s." << std::endl;

  return EXIT_SUCCESS;
}
