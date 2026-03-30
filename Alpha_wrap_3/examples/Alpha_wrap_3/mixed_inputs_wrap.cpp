/**
 * @file mixed_inputs_wrap.cpp
 * @brief 混合输入 Alpha Wrap 包面示例（技术点 2.2.1 包面核心算法）
 *
 * 【功能概述】
 *   演示如何将三种不同维度的几何数据——三角面片汤（2D 曲面）、线段/多段线（1D 特征）、
 *   点云（0D 采样点）——通过 Oracle 链式嵌套机制一次性输入 Alpha Wrap 算法，
 *   生成一个统一的、水密的、无自交的包络表面网格。
 *
 * 【核心概念】
 *   - Oracle 链式组合：Point_set_oracle<K, Segment_soup_oracle<K, Triangle_soup_oracle<K>>>
 *     每层 Oracle 负责处理一种维度的输入，内层嵌套外层，形成统一的距离查询接口。
 *   - Alpha 参数：控制包面精度（值越小越贴合原始几何，但网格越密）。
 *     公式：alpha = 包围盒对角线 / relative_alpha。relative_alpha 默认 15。
 *   - Offset 参数：控制包面与原始几何的偏移距离（安全间隙）。
 *     公式：offset = 包围盒对角线 / relative_offset。relative_offset 默认 450。
 *
 * 【运行方式】
 *   mixed_inputs_wrap [三角面片汤.off] [多段线.txt] [点云.ply] [relative_alpha] [relative_offset]
 *   - 默认输入：meshes/armadillo.off + images/420.polylines.txt + points_3/ball.ply
 *   - 默认参数：relative_alpha=15, relative_offset=450
 *   - 输出文件：{面片名}_{线段名}_{点云名}_{alpha}_{offset}.off（水密三角网格）
 *
 * 【对应技术点】
 *   2.2.1 包面核心算法 - 混合维度输入支持、Oracle 链式架构
 *   2.2.3 表面网格生成 - 从异构数据生成统一表面
 */
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/alpha_wrap_3.h>
#include <CGAL/Real_timer.h>
#include <CGAL/IO/read_points.h>
#include <CGAL/IO/polygon_soup_io.h>

#include <iostream>
#include <string>

namespace AW3 = CGAL::Alpha_wraps_3;
namespace PMP = CGAL::Polygon_mesh_processing;

// ========== 类型定义 ==========
using K = CGAL::Exact_predicates_inexact_constructions_kernel; // 精确谓词 + 非精确构造核（性能优先）
using Point_3 = K::Point_3;      // 三维点
using Segment_3 = K::Segment_3;  // 三维线段

using Segments = std::vector<Segment_3>;        // 线段集合（1D 特征输入）
using Points = std::vector<Point_3>;            // 点集合（0D 点云输入）
using Face = std::array<std::size_t, 3>;        // 三角面片（三个顶点索引）
using Faces = std::vector<Face>;                // 面片集合（2D 三角面片汤）

using Mesh = CGAL::Surface_mesh<Point_3>;       // 输出的表面网格类型

int main(int argc, char** argv)
{
  // ========== 第一步：读取三种输入数据 ==========
  // 输入 1：三角面片汤（.off 格式）— 可以是非流形、有间隙的"脏"网格
  const std::string ts_filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/armadillo.off");
  // 输入 2：线段/多段线（.txt 格式）— 代表特征线、边界线等 1D 约束
  const std::string ss_filename = (argc > 2) ? argv[2] : CGAL::data_file_path("images/420.polylines.txt");
  // 输入 3：点云（.ply 格式）— 离散采样点
  const std::string ps_filename = (argc > 3) ? argv[3] : CGAL::data_file_path("points_3/ball.ply");

  std::cout << "Triangle soup input: " << ts_filename << std::endl;
  std::cout << "Segment soup input: " << ss_filename << std::endl;
  std::cout << "Point set input: " << ps_filename << std::endl;

  // --- 读取三角面片汤：顶点数组 + 面片索引数组（非连接的 polygon soup）---
  Points points;
  Faces faces;
  if(!CGAL::IO::read_polygon_soup(ts_filename, points, faces) || points.empty() || faces.empty())
  {
    std::cerr << "Invalid soup input: " << ts_filename << std::endl;
    return EXIT_FAILURE;
  }
  std::cout << points.size() << " points (triangle soup)" << std::endl;

  // --- 读取多段线并拆分为线段：每条多段线由 [长度 点1 点2 ... 点N] 表示 ---
  std::ifstream ifs(ss_filename);
  Segments segments;  // 将多段线拆成独立线段存储
  int len = 0;
  while(ifs >> len)
  {
    std::vector<Point_3> polyline;
    while(len--)
    {
      Point_3 point;
      ifs >> point;
      polyline.push_back(point);
    }

    if(polyline.size() >= 2)
    {
      for(std::size_t i=0; i<polyline.size() - 1; ++i)
        segments.emplace_back(polyline[i], polyline[i+1]);
    }
  }
  std::cout << segments.size() << " segments (segment soup)" << std::endl;

  // --- 读取点云 ---
  Points ps_points;
  if(!CGAL::IO::read_points(ps_filename, std::back_inserter(ps_points)))
  {
    std::cerr << "Invalid point set input: " << ps_filename << std::endl;
    return EXIT_FAILURE;
  }
  std::cout << ps_points.size() << " points (point set)" << std::endl;

  // ========== 第二步：计算 Alpha / Offset 参数 ==========
  // relative_alpha: 值越大 -> alpha 越小 -> 包面越精细（默认 15，合理范围 5~100）
  // relative_offset: 值越大 -> offset 越小 -> 包面越贴合（默认 450，合理范围 100~2000）
  const double relative_alpha = (argc > 4) ? std::stod(argv[4]) : 15.;
  const double relative_offset = (argc > 5) ? std::stod(argv[5]) : 450.;

  // 计算所有输入数据的联合包围盒
  CGAL::Bbox_3 bbox = bbox_3(std::cbegin(points), std::cend(points));
  CGAL::Bbox_3 ps_bbox = bbox_3(std::cbegin(ps_points), std::cend(ps_points));
  bbox += ps_bbox; // 合并包围盒

  // 包围盒对角线长度 — 作为归一化基准
  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));
  const double alpha = diag_length / relative_alpha;   // 实际 alpha 值（单位：模型坐标）
  const double offset = diag_length / relative_offset; // 实际 offset 值（单位：模型坐标）

  CGAL::Real_timer t;
  t.start();

  // ========== 第三步：构建 Oracle 链式架构 ==========
  // Oracle 嵌套顺序：Point_set -> Segment_soup -> Triangle_soup（外层包内层）
  // 每层 Oracle 提供对应维度数据的距离查询能力
  using TS_Oracle = CGAL::Alpha_wraps_3::internal::Triangle_soup_oracle<K>;           // 最内层：三角面片
  using SS_Oracle = CGAL::Alpha_wraps_3::internal::Segment_soup_oracle<K, TS_Oracle>; // 中间层：线段
  using Oracle = CGAL::Alpha_wraps_3::internal::Point_set_oracle<K, SS_Oracle>;       // 最外层：点云

  TS_Oracle ts_oracle(K{});           // 创建三角面片 Oracle 实例
  SS_Oracle ss_oracle(ts_oracle);      // 创建线段 Oracle，接收内层三角面片 Oracle
  Oracle oracle(ss_oracle);            // 创建点云 Oracle，接收内层线段 Oracle

  // 向 Oracle 注入三种数据
  oracle.add_triangle_soup(points, faces, CGAL::parameters::default_values()); // 注入面片汤
  oracle.add_segments(segments, CGAL::parameters::default_values());           // 注入线段数据
  oracle.add_points(ps_points, CGAL::parameters::default_values());            // 注入点云数据

  // ========== 第四步：执行 Alpha Wrap 包面 ==========
  CGAL::Alpha_wraps_3::internal::Alpha_wrapper_3<Oracle> aw3(oracle); // 创建包面器

  Mesh wrap;                  // 输出网格（水密、无自交的三角表面网格）
  aw3(alpha, offset, wrap);   // 执行包面：alpha 控制精度，offset 控制偏移

  t.stop();
  std::cout << "Took " << t.time() << std::endl;

  // ========== 第五步：输出包面结果 ==========
  // 输出文件名格式：{面片名}_{线段名}_{点云名}_{alpha}_{offset}.off
  // 例如：armadillo_420_ball_15_450.off
  std::string ts_name = std::string(ts_filename);
  ts_name = ts_name.substr(ts_name.find_last_of("/") + 1, ts_name.length() - 1);
  ts_name = ts_name.substr(0, ts_name.find_last_of("."));
  std::string ss_name = std::string(ss_filename);
  ss_name = ss_name.substr(ss_name.find_last_of("/") + 1, ss_name.length() - 1);
  ss_name = ss_name.substr(0, ss_name.find_last_of("."));
  std::string ps_name = std::string(ps_filename);
  ps_name = ps_name.substr(ps_name.find_last_of("/") + 1, ps_name.length() - 1);
  ps_name = ps_name.substr(0, ps_name.find_last_of("."));
  std::string output_name = ts_name + "_" + ss_name + "_"  + ps_name + "_"
                                  + std::to_string(static_cast<int>(relative_alpha)) + "_"
                                  + std::to_string(static_cast<int>(relative_offset)) + ".off";
  std::cout << "Writing to " << output_name << std::endl;
  // 以 .off 格式写出水密包面网格，精度 17 位（双精度全精度）
  CGAL::IO::write_polygon_mesh(output_name, wrap, CGAL::parameters::stream_precision(17));

  return EXIT_SUCCESS;
}
