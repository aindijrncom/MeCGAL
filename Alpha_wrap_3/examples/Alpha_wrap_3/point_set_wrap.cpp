/**
 * @file point_set_wrap.cpp
 * @brief 点云 Alpha Wrap 包面示例（技术点 2.2.1 包面核心算法）
 *
 * 【功能概述】
 *   读入纯点云文件（.pwn/.ply/.xyz），Alpha Wrap 从离散采样点生成
 *   水密流形的表面网格。这是三维扫描/点云重建的典型场景。
 *
 * 【运行方式】
 *   point_set_wrap [输入.pwn] [relative_alpha] [relative_offset]
 *   - 默认输入：points_3/oni.pwn（鬼面点云，含法线）
 *   - 默认参数：relative_alpha=10（较精细）, relative_offset=300
 *   - 输出：{basename}_{alpha}_{offset}.off
 *
 * 【核心参数】
 *   - relative_alpha：控制包面精度。点云输入建议用较小值（10~20）以获取贴合采样的表面
 *   - relative_offset：控制偏移间距。点云用较小 offset 以避免包面过大偏离采样点
 *
 * 【对应技术点】
 *   2.2.1 包面核心算法 - 点云输入支持、表面重建
 */
#include "output_helper.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/alpha_wrap_3.h>
#include <CGAL/IO/read_points.h>
#include <CGAL/Real_timer.h>

#include <iostream>
#include <string>

// ========== 类型定义 ==========
using K = CGAL::Exact_predicates_inexact_constructions_kernel; // 精确谓词 + 非精确构造
using Point_3 = K::Point_3;                      // 三维点

using Point_container = std::vector<Point_3>;    // 点云容器
using Mesh = CGAL::Surface_mesh<Point_3>;        // 输出网格类型

int main(int argc, char** argv)
{
  // ========== 第一步：读取点云数据 ==========
  // 支持 .pwn（含法线）、.ply、.xyz、.las 等格式
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("points_3/oni.pwn");
  std::cout << "Reading " << filename << "..." << std::endl;

  Point_container points;
  if(!CGAL::IO::read_points(filename, std::back_inserter(points)) || points.empty())
  {
    std::cerr << "Invalid input:" << filename << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << points.size() << " points" << std::endl;

  // ========== 第二步：计算 Alpha / Offset 参数 ==========
  // 点云用较小的 relative_alpha（10）以获取更贴合采样表面的包面
  const double relative_alpha = (argc > 2) ? std::stod(argv[2]) : 10.;
  const double relative_offset = (argc > 3) ? std::stod(argv[3]) : 300.;

  // 计算点云包围盒
  CGAL::Bbox_3 bbox = CGAL::bbox_3(std::cbegin(points), std::cend(points));
  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));
  const double alpha = diag_length / relative_alpha;   // 实际 alpha：控制精细程度
  const double offset = diag_length / relative_offset; // 实际 offset：控制偏移间距
  std::cout << "absolute alpha = " << alpha << " absolute offset = " << offset << std::endl;

  // ========== 第三步：执行 Alpha Wrap 包面 ==========
  CGAL::Real_timer t;
  t.start();

  Mesh wrap; // 输出：水密、无自交的三角表面网格
  // 点云版 API：只需传入点集（无面片），算法自动推断表面
  CGAL::alpha_wrap_3(points, alpha, offset, wrap);

  t.stop();
  std::cout << "Result: " << num_vertices(wrap) << " vertices, " << num_faces(wrap) << " faces" << std::endl;
  std::cout << "Took " << t.time() << " s." << std::endl;

  // ========== 第四步：保存结果 ==========
  const std::string output_name = generate_output_name(filename, relative_alpha, relative_offset);
  std::cout << "Writing to " << output_name << std::endl;
  // 输出 .off 格式，精度 17 位
  CGAL::IO::write_polygon_mesh(output_name, wrap, CGAL::parameters::stream_precision(17));

  return EXIT_SUCCESS;
}
