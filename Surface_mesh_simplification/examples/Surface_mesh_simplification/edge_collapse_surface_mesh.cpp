/**
 * @file edge_collapse_surface_mesh.cpp
 * @brief 基础边折叠网格简化示例（技术点 2.1.3 特征处理 + 2.3.2 后处理简化）
 *
 * 【功能概述】
 *   使用 Lindstrom-Turk 代价函数（默认）+ 边数比率停止条件进行网格简化。
 *   将输入网格的边数减少到原来的指定比例（默认 10%）。
 *
 * 【运行方式】
 *   edge_collapse_surface_mesh [输入.off] [stop_ratio] [输出.off]
 *   - 默认输入：meshes/cube-subdivided.off
 *   - 默认 stop_ratio：0.1（保留 10% 的边）
 *   - 默认输出：out.off
 *
 * 【核心概念】
 *   - Edge Collapse：将一条边收缩为一个点，每次减少 1 个顶点 + 2 个面
 *   - Lindstrom-Turk：基于体积/面积/形状的代价函数，全局最优解
 *   - Edge_count_ratio_stop_predicate：按边数比例控制简化程度
 *
 * 【对应技术点】
 *   2.1.3 特征处理（特征抹除）+ 2.3.2 后处理简化
 */
#include <CGAL/Simple_cartesian.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/Surface_mesh_simplification/edge_collapse.h>
#include <CGAL/Surface_mesh_simplification/Policies/Edge_collapse/Edge_count_ratio_stop_predicate.h>

#include <chrono>
#include <fstream>
#include <iostream>

typedef CGAL::Simple_cartesian<double>               Kernel;
typedef Kernel::Point_3                              Point_3;
typedef CGAL::Surface_mesh<Point_3>                  Surface_mesh;

namespace SMS = CGAL::Surface_mesh_simplification;

int main(int argc, char** argv)
{
  Surface_mesh surface_mesh;
  // ========== 第一步：读取三角网格 ==========
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/cube-subdivided.off");
  if(!CGAL::IO::read_polygon_mesh(filename, surface_mesh))
  {
    std::cerr << "Failed to read input mesh: " << filename << std::endl;
    return EXIT_FAILURE;
  }

  if(!CGAL::is_triangle_mesh(surface_mesh))
  {
    std::cerr << "Input geometry is not triangulated." << std::endl;
    return EXIT_FAILURE;
  }

  std::chrono::steady_clock::time_point start_time = std::chrono::steady_clock::now();

  std::cout << num_vertices(surface_mesh) << " vertices, " << num_edges(surface_mesh) << " edges (BEFORE)" << std::endl;

  // ========== 第二步：边折叠简化 ==========
  // Edge_count_ratio_stop_predicate：当边数降到初始边数的 stop_ratio 时停止
  double stop_ratio = (argc > 2) ? std::stod(argv[2]) : 0.1; // 保留 10%
  SMS::Edge_count_ratio_stop_predicate<Surface_mesh> stop(stop_ratio);

  // Lindstrom-Turk 代价函数（默认）：全局最优决策每次折叠哪条边
  int r = SMS::edge_collapse(surface_mesh, stop);

  std::chrono::steady_clock::time_point end_time = std::chrono::steady_clock::now();

  std::cout << "\nFinished!\n" << r << " edges removed.\n" << surface_mesh.number_of_edges() << " final edges.\n";
  std::cout << "Time elapsed: " << std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time).count() << "ms" << std::endl;

  // ========== 第三步：输出简化结果 ==========
  CGAL::IO::write_polygon_mesh((argc > 3) ? argv[3] : "out.off", surface_mesh, CGAL::parameters::stream_precision(17));

  return EXIT_SUCCESS;
}
