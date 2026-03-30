/**
 * @file triangle_mesh_wrap.cpp
 * @brief 三角网格 Alpha Wrap 包面入门示例（技术点 2.2.1 包面核心算法）
 *
 * 【功能概述】
 *   读入一个完整的三角表面网格（Surface_mesh），调用 alpha_wrap_3() 一键生成
 *   水密、流形、无自交的包裹网格。这是最简单的 Alpha Wrap 入门示例。
 *
 * 【运行方式】
 *   triangle_mesh_wrap [输入.off] [relative_alpha] [relative_offset]
 *   - 默认输入：meshes/armadillo.off
 *   - 默认参数：relative_alpha=20, relative_offset=600
 *   - 输出：{basename}_{alpha}_{offset}.off
 *
 * 【核心参数】
 *   - relative_alpha：控制包面精度，alpha = 包围盒对角线 / relative_alpha
 *   - relative_offset：控制偏移距离，offset = 包围盒对角线 / relative_offset
 *
 * 【对应技术点】
 *   2.2.1 包面核心算法 - 水密/流形/无自交保证
 */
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
using Point_3 = K::Point_3;

using Mesh = CGAL::Surface_mesh<Point_3>;

int main(int argc, char** argv)
{
  // ========== 第一步：读取三角网格 ==========
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/armadillo.off");
  std::cout << "Reading " << filename << "..." << std::endl;

  Mesh mesh;
  if(!PMP::IO::read_polygon_mesh(filename, mesh) || is_empty(mesh) || !is_triangle_mesh(mesh))
  {
    std::cerr << "Invalid input:" << filename << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Input: " << num_vertices(mesh) << " vertices, " << num_faces(mesh) << " faces" << std::endl;

  // ========== 第二步：计算 Alpha / Offset ==========
  const double relative_alpha = (argc > 2) ? std::stod(argv[2]) : 600.;
  const double relative_offset = (argc > 3) ? std::stod(argv[3]) : 12000.;

  CGAL::Bbox_3 bbox = CGAL::Polygon_mesh_processing::bbox(mesh);
  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));

  const double alpha = diag_length / relative_alpha;   // 实际 alpha：控制包面精细度
  const double offset = diag_length / relative_offset; // 实际 offset：控制与原始表面间距
  std::cout << "alpha: " << alpha << ", offset: " << offset << std::endl;

  // ========== 第三步：执行 Alpha Wrap 包面 ==========
  CGAL::Real_timer t;
  t.start();

  Mesh wrap; // 输出：水密、流形、无自交的包面网格
  // 三角网格版 API：直接传入 Surface_mesh
  CGAL::alpha_wrap_3(mesh, alpha, offset, wrap);

  t.stop();
  std::cout << "Result: " << num_vertices(wrap) << " vertices, " << num_faces(wrap) << " faces" << std::endl;
  std::cout << "Took " << t.time() << " s." << std::endl;

  // ========== 第四步：保存包面结果 ==========
  const std::string output_name = generate_output_name(filename, relative_alpha, relative_offset);
  std::cout << "Writing to " << output_name << std::endl;
  CGAL::IO::write_polygon_mesh(output_name, wrap, CGAL::parameters::stream_precision(17)); // 17位双精度

  return EXIT_SUCCESS;
}
