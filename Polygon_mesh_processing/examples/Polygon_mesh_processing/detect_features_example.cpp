/**
 * @file detect_features_example.cpp
 * @brief 特征边检测与面片分割示例（技术点 2.1.3 特征处理）
 *
 * 【功能概述】
 *   按二面角阈值自动检测尖锐边（sharp edges），并将网格分割为
 *   多个光滑面片区域（surface patches）。这是特征线检测的基础示例。
 *
 * 【运行方式】
 *   detect_features_example [输入.off]
 *   - 默认输入：meshes/P.off
 *   - 输出：尖锐边数 + 面片区域数
 *
 * 【核心参数】
 *   sharp_edges_segmentation(网格, 角度阈值, ...)
 *   - 90°：二面角 > 90° 的边为尖锐边
 *   - edge_is_feature：布尔映射，标记哪些边是特征边
 *   - face_patch_id：每个面属于哪个光滑区域
 *
 * 【对应技术点】
 *   2.1.3 特征处理 - 特征线检测、面片分割
 */
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/Polygon_mesh_processing/detect_features.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>

#include <iostream>
#include <string>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Surface_mesh<K::Point_3>                      Mesh;
typedef boost::graph_traits<Mesh>::face_descriptor          face_descriptor;

namespace PMP = CGAL::Polygon_mesh_processing;

int main(int argc, char* argv[])
{
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/P.off");

  Mesh mesh;
  if(!PMP::IO::read_polygon_mesh(filename, mesh))
  {
    std::cerr << "Invalid input." << std::endl;
    return 1;
  }

  typedef boost::property_map<Mesh, CGAL::edge_is_feature_t>::type EIFMap;
  typedef boost::property_map<Mesh, CGAL::face_patch_id_t<int> >::type PIMap;
  typedef boost::property_map<Mesh, CGAL::vertex_incident_patches_t<int> >::type VIMap;

  // ========== 获取 property maps ==========
  EIFMap eif = get(CGAL::edge_is_feature, mesh);                 // 边是否为特征边
  PIMap pid = get(CGAL::face_patch_id_t<int>(), mesh);           // 面属于哪个 patch
  VIMap vip = get(CGAL::vertex_incident_patches_t<int>(), mesh); // 顶点邻接的 patch 集合

  // ========== 执行特征边检测 + 面片分割 ==========
  // 参数 90：二面角阈值为 90°，大于此角的边为尖锐边
  std::size_t number_of_patches
    = PMP::sharp_edges_segmentation(mesh, 90, eif, pid,
                                    CGAL::parameters::vertex_incident_patches_map(vip));

  // ========== 统计特征边数量 ==========
  std::size_t nb_sharp_edges = 0;
  for(boost::graph_traits<Mesh>::edge_descriptor e : edges(mesh))
  {
    if(get(eif, e)) // 检查 edge_is_feature 标记
      ++nb_sharp_edges;
  }

  std::cout << "This mesh contains " << nb_sharp_edges << " sharp edges" << std::endl;
  std::cout << " and " << number_of_patches << " surface patches." << std::endl;

  return 0;
}
