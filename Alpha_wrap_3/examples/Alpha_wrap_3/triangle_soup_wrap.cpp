/**
 * @file triangle_soup_wrap.cpp
 * @brief 三角面片汤 Alpha Wrap 包面示例（技术点 2.2.1 包面核心算法）
 *
 * 【功能概述】
 *   读入非流形、不定向、有间隙的“脏”三角面片汤（polygon soup），
 *   Alpha Wrap 直接生成水密、流形、无自交的包裹网格，无需任何预处理修复。
 *   这是 Alpha Wrap 最典型的使用场景——“脏数据进，干净网格出”。
 *
 * 【运行方式】
 *   triangle_soup_wrap [输入.off] [relative_alpha] [relative_offset]
 *   - 默认输入：meshes/blobby-shuffled.off（打乱顺序的不定向面片汤）
 *   - 默认参数：relative_alpha=20, relative_offset=600
 *   - 输出：{basename}_{alpha}_{offset}.off（水密包面网格）
 *
 * 【核心参数】
 *   - relative_alpha：控制包面精度，值越大 alpha 越小，网格越密（默认 20）
 *   - relative_offset：控制偏移距离，值越大 offset 越小，越贴合原始几何（默认 600）
 *
 * 【对应技术点】
 *   2.2.1 包面核心算法 - 脏数据包面、无需预修复
 */
#include "output_helper.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/alpha_wrap_3.h>
#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/IO/polygon_soup_io.h>
#include <CGAL/Real_timer.h>

#include <array>
#include <iostream>
#include <string>
#include <vector>

namespace AW3 = CGAL::Alpha_wraps_3;

// ========== 类型定义 ==========
using K = CGAL::Exact_predicates_inexact_constructions_kernel; // 精确谓词 + 非精确构造
using Point_3 = K::Point_3;           // 三维点

using Mesh = CGAL::Surface_mesh<Point_3>; // 输出网格类型

int main(int argc, char** argv)
{
  std::cout.precision(17);

  // ========== 第一步：读取面片汤输入 ==========
  // 输入文件可以是非流形、不定向的 .off 文件（典型脏数据）
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/blobby-shuffled.off");
  std::cout << "Reading " << filename << "..." << std::endl;

  std::vector<Point_3> points;                       // 顶点数组
  std::vector<std::array<std::size_t, 3> > faces;     // 面片索引数组（每个面 3 个顶点）
  if(!CGAL::IO::read_polygon_soup(filename, points, faces) || faces.empty())
  {
    std::cerr << "Invalid input:" << filename << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Input: " << points.size() << " points, " << faces.size() << " faces" << std::endl;

  // ========== 第二步：计算 Alpha / Offset 参数 ==========
  // relative_alpha=20 表示 alpha = 包围盒对角线/20，值越大精度越高
  const double relative_alpha = (argc > 2) ? std::stod(argv[2]) : 20.;
  const double relative_offset = (argc > 3) ? std::stod(argv[3]) : 600.;

  // 计算所有顶点的包围盒
  CGAL::Bbox_3 bbox;
  for(const Point_3& p : points)
    bbox += p.bbox();

  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));

  const double alpha = diag_length / relative_alpha;   // 实际 alpha：控制包面精细程度
  const double offset = diag_length / relative_offset; // 实际 offset：控制与原始表面的间距

  // ========== 第三步：执行 Alpha Wrap 包面 ==========
  CGAL::Real_timer t;
  t.start();

  Mesh wrap; // 输出：水密、无自交的三角表面网格
  // 核心 API：直接从面片汤生成包面，无需预先修复非流形或间隙
  CGAL::alpha_wrap_3(points, faces, alpha, offset, wrap);

  t.stop();
  std::cout << "Result: " << num_vertices(wrap) << " vertices, " << num_faces(wrap) << " faces" << std::endl;
  std::cout << "Took " << t.time() << " s." << std::endl;

  // ========== 第四步：保存包面结果 ==========
  const std::string output_name = generate_output_name(filename, relative_alpha, relative_offset);
  std::cout << "Writing to " << output_name << std::endl;
  // 输出 .off 格式，精度 17 位（双精度全精度）
  CGAL::IO::write_polygon_mesh(output_name, wrap, CGAL::parameters::stream_precision(17));

  return EXIT_SUCCESS;
}
