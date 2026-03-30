/**
 * @file self_intersections_example.cpp
 * @brief 自相交检测示例（技术点 2.1.1 错误检测）
 *
 * 【功能概述】
 *   检测三角网格是否存在自相交，提供两种模式：
 *   1. does_self_intersect()：快速布尔判定（是/否）
 *   2. self_intersections()：枚举所有相交面片对
 *   均支持 Parallel_if_available_tag 并行加速
 *
 * 【运行方式】
 *   self_intersections_example [输入.off]
 *   - 默认输入：meshes/pig.off
 *   - 输出：相交判定结果 + 相交面片对数量 + 耗时
 *
 * 【算法原理】
 *   基于 AABB Tree 加速的三角面片对相交测试，
 *   复杂度 O(n log n)，支持 TBB 并行加速
 *
 * 【对应技术点】
 *   2.1.1 错误检测 - 自相交检测
 */
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>

#include <CGAL/Real_timer.h>
#include <CGAL/tags.h>

#include <iostream>
#include <iterator>
#include <string>
#include <vector>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Surface_mesh<K::Point_3>                      Mesh;
typedef boost::graph_traits<Mesh>::face_descriptor          face_descriptor;

namespace PMP = CGAL::Polygon_mesh_processing;

int main(int argc, char* argv[])
{
  // ========== 第一步：读取网格 ==========
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/pig.off");

  Mesh mesh;
  if(!PMP::IO::read_polygon_mesh(filename, mesh) || !CGAL::is_triangle_mesh(mesh))
  {
    std::cerr << "Invalid input." << std::endl;
    return 1;
  }

  // 检查是否启用了 TBB 并行后端
  std::cout << "Using parallel mode? " << std::is_same<CGAL::Parallel_if_available_tag, CGAL::Parallel_tag>::value << std::endl;

  // ========== 第二步：快速布尔判定（是/否自相交）==========
  CGAL::Real_timer timer;
  timer.start();

  bool intersecting = PMP::does_self_intersect<CGAL::Parallel_if_available_tag>(mesh, CGAL::parameters::vertex_point_map(get(CGAL::vertex_point, mesh)));
  std::cout << (intersecting ? "There are self-intersections." : "There is no self-intersection.") << std::endl;
  std::cout << "Elapsed time (does self intersect): " << timer.time() << std::endl;

  timer.reset();

  // ========== 第三步：枚举所有相交面片对 ==========
  std::vector<std::pair<face_descriptor, face_descriptor> > intersected_tris;
  // 输出所有相交的面片对，可用于可视化或修复
  PMP::self_intersections<CGAL::Parallel_if_available_tag>(faces(mesh), mesh, std::back_inserter(intersected_tris));
  std::cout << intersected_tris.size() << " pairs of triangles intersect." << std::endl;

  std::cout << "Elapsed time (self intersections): " << timer.time() << std::endl;

  return EXIT_SUCCESS;
}
