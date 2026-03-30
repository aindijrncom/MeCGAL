/**
 * @file wrap_from_cavity.cpp
 * @brief 内部空腔包面示例（技术点 2.2.3 多种包面方式）
 *
 * 【功能概述】
 *   演示如何通过提供内部种子点（seed points），让 Alpha Wrap 从内向外包裹空腔，
 *   而非默认的从外向内。适用于内部流道、腔体等场景。
 *
 * 【核心机制】
 *   - seed_points 参数：用户提供一个或多个位于目标表面内部的点
 *   - 算法自动判断种子点是否可用（基于到 offset 的距离、alpha 值等条件）
 *   - 内部实现见 Alpha_wrap_3::initialize_from_cavities()
 *
 * 【运行方式】
 *   wrap_from_cavity [输入.off] [relative_alpha] [relative_offset]
 *   - 默认输入：meshes/armadillo.off
 *   - 默认参数：relative_alpha=40（较粗）, relative_offset=600
 *   - 种子点：(0, 50, 0)（armadillo 腰部内部的一个点）
 *   - 输出：{basename}_cavity_{alpha}_{offset}.off
 *
 * 【对应技术点】
 *   2.2.3 多种包面方式 - 内部空腔包面、指定区域包面
 */
#include "output_helper.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/alpha_wrap_3.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>

#include <iostream>
#include <string>

namespace PMP = CGAL::Polygon_mesh_processing;

using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point_3 = K::Point_3;

using Mesh = CGAL::Surface_mesh<Point_3>;

int main(int argc, char** argv)
{
  // ========== 第一步：读取输入网格 ==========
  // 这里输入是一个完整的三角网格（非 soup）
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/armadillo.off");
  std::cout << "Reading " << filename << "..." << std::endl;

  Mesh input;
  if(!PMP::IO::read_polygon_mesh(filename, input) ||
     is_empty(input) || !is_triangle_mesh(input))
  {
    std::cerr << "Invalid input:" << filename << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Input: " << num_vertices(input) << " vertices, " << num_faces(input) << " faces" << std::endl;

  // ========== 第二步：计算 Alpha / Offset 参数 ==========
  // 内腔包面用较大的 relative_alpha（40），产生较粗的包面
  const double relative_alpha = (argc > 2) ? std::stod(argv[2]) : 40.;
  const double relative_offset = (argc > 3) ? std::stod(argv[3]) : 600.;

  // 计算输入网格的包围盒
  CGAL::Bbox_3 bbox = CGAL::Polygon_mesh_processing::bbox(input);
  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));

  const double alpha = diag_length / relative_alpha;
  const double offset = diag_length / relative_offset;

  // ========== 第三步：执行内腔包面 ==========
  CGAL::Real_timer t;
  t.start();

  // 提供内部种子点 — 算法从这些点开始向外扩展包面
  // 可以提供多个种子点，算法自动判断哪些可用
  // 条件：种子点必须在表面内部，且到 offset 边界有足够距离
  std::vector<Point_3> seeds =
  {
    Point_3(0, 50, 0) // armadillo 腰部内部的一个点
  };

  Mesh wrap; // 输出：内腔包面结果（水密表面）
  // seed_points 参数告诉算法从内部向外包裹，而非默认的从外向内
  alpha_wrap_3(input, alpha, offset, wrap, CGAL::parameters::seed_points(std::ref(seeds)));

  t.stop();
  std::cout << "Result: " << num_vertices(wrap) << " vertices, " << num_faces(wrap) << " faces" << std::endl;
  std::cout << "Took " << t.time() << " s." << std::endl;

  // ========== 第四步：输出结果 ==========
  // 输出文件名包含 "cavity" 后缀以区别于普通包面
  std::string input_name = std::string(filename);
  input_name = input_name.substr(input_name.find_last_of("/") + 1, input_name.length() - 1);
  input_name = input_name.substr(0, input_name.find_last_of("."));
  std::string output_name = input_name + "_cavity_" + std::to_string(static_cast<int>(relative_alpha))
                            + "_" + std::to_string(static_cast<int>(relative_offset)) + ".off";
  std::cout << "Writing to " << output_name << std::endl;
  // 输出 .off 格式，精度 17 位
  CGAL::IO::write_polygon_mesh(output_name, wrap, CGAL::parameters::stream_precision(17));

  return EXIT_SUCCESS;
}
