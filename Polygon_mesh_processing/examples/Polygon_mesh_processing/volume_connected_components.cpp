/**
 * @file volume_connected_components.cpp
 * @brief 体积连通分量分析示例（技术点 2.2.5 防泄漏）
 *
 * 【功能概述】
 *   识别封闭体积、检测泄漏（非封闭区域）、导出各连通体。
 *   error_codes 报告每个体积的有效性，非 VALID_VOLUME 表示存在泄漏。
 *
 * 【运行方式】
 *   volume_connected_components [输入.off]
 *   - 默认输入：meshes/blobby.off
 *   - 输出：vol_0.off, vol_1.off, ... 各体积网格
 *
 * 【对应技术点】
 *   2.2.5 防泄漏 - 水密性验证
 */
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>

#include <CGAL/boost/graph/Face_filtered_graph.h>

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

typedef CGAL::Exact_predicates_inexact_constructions_kernel   Kernel;
typedef CGAL::Surface_mesh<Kernel::Point_3>                   Mesh;

namespace PMP = CGAL::Polygon_mesh_processing;
namespace params = CGAL::parameters;

int main(int argc, char** argv)
{
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/blobby.off");

  Mesh mesh;
  if(!PMP::IO::read_polygon_mesh(filename, mesh))
  {
    std::cerr << "Invalid input." << std::endl;
    return 1;
  }

  // ========== 第一步：为每个面分配体积 ID ==========
  Mesh::Property_map<Mesh::Face_index, std::size_t> vol_id_map =
    mesh.add_property_map<Mesh::Face_index, std::size_t>().first;

  // ========== 第二步：计算体积连通分量 ==========
  std::vector<PMP::Volume_error_code> err_codes; // 每个体积的有效性状态
  std::size_t nb_vol = PMP::volume_connected_components(mesh, vol_id_map,
                                                        params::error_codes(std::ref(err_codes)));
  std::cout << "Found " << nb_vol << " volumes\n";

  // ========== 第三步：导出各体积 ==========
  typedef CGAL::Face_filtered_graph<Mesh> Filtered_graph; // 过滤图：按体积 ID 过滤面
  Filtered_graph vol_mesh(mesh, 0, vol_id_map);
  for(std::size_t id = 0; id < nb_vol; ++id)
  {
    if(err_codes[id] != PMP::VALID_VOLUME) // 非 VALID_VOLUME 表示泄漏
      std::cerr << "There is an issue with volume #" << id << "\n";

    if(id > 0)
      vol_mesh.set_selected_faces(id, vol_id_map);

    Mesh out;
    CGAL::copy_face_graph(vol_mesh, out);
    std::ostringstream oss;
    oss << "vol_" << id <<".off";
    std::ofstream os(oss.str().data());
    os << out;
  }
  return 0;
}
