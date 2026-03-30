/**
 * @file connected_components_example.cpp
 * @brief 连通分量分析示例（技术点 2.1.1/2.1.3/2.2.5）
 *
 * 【功能概述】
 *   演示三种连通分量操作：
 *   1. 无约束连通分量提取
 *   2. 二面角约束分割（尖锐边作为分割边界）
 *   3. 小碎片过滤（keep_large / keep_largest）
 *
 * 【运行方式】
 *   connected_components_example [输入.off]
 *   - 默认输入：meshes/blobby_3cc.off
 *   - 输出：各连通分量的面片数 + 过滤后结果
 *
 * 【核心概念】
 *   - Constraint 模板：自定义二面角边约束，operator[] 返回 true 表示该边为尖锐边
 *   - keep_large_connected_components：删除面数 < 阈值的小碎片
 *   - keep_largest_connected_components：仅保留最大的 N 个分量
 *
 * 【对应技术点】
 *   2.1.1 错误检测 + 2.1.3 特征处理 + 2.2.5 防泄漏
 */
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>

#include <boost/iterator/function_output_iterator.hpp>
#include <boost/property_map/property_map.hpp>

#include <iostream>
#include <iterator>
#include <map>
#include <string>

typedef CGAL::Exact_predicates_inexact_constructions_kernel Kernel;
typedef Kernel::Point_3                                     Point;
typedef Kernel::Compare_dihedral_angle_3                    Compare_dihedral_angle_3;

typedef CGAL::Surface_mesh<Point>                           Mesh;

namespace PMP = CGAL::Polygon_mesh_processing;

/**
 * 自定义边约束：当边的二面角小于阈值 bound 时返回 true
 * 这样的尖锐边会作为连通分量的分割边界
 */
template <typename G>
struct Constraint
{
  typedef typename boost::graph_traits<G>::edge_descriptor edge_descriptor;
  typedef boost::readable_property_map_tag      category;
  typedef bool                                  value_type;
  typedef bool                                  reference;
  typedef edge_descriptor                       key_type;

  Constraint()
    :g_(NULL)
  {}

  Constraint(G& g, double bound)
    : g_(&g), bound_(bound)
  {}

  // 比较二面角与阈值，SMALLER 表示尖锐边
  value_type operator[](edge_descriptor e) const
  {
    const G& g = *g_;
    return compare_(g.point(source(e, g)),
                    g.point(target(e, g)),
                    g.point(target(next(halfedge(e, g), g), g)),
                    g.point(target(next(opposite(halfedge(e, g), g), g), g)),
                   bound_) == CGAL::SMALLER;
  }

  friend inline
  value_type get(const Constraint& m, const key_type k)
  {
    return m[k];
  }

  const G* g_;
  Compare_dihedral_angle_3 compare_;
  double bound_;
};


template <typename PM>
struct Put_true
{
  Put_true(const PM pm)
    :pm(pm)
  {}

  template <typename T>
  void operator()(const T& t)
  {
    put(pm, t, true);
  }

  PM pm;
};


int main(int argc, char* argv[])
{
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/blobby_3cc.off");

  Mesh mesh;
  if(!PMP::IO::read_polygon_mesh(filename, mesh))
  {
    std::cerr << "Invalid input." << std::endl;
    return 1;
  }

  typedef boost::graph_traits<Mesh>::face_descriptor face_descriptor;
  // 二面角阈值：cos(0.75π) ≈ -0.707，即 135°，小于此角的边视为尖锐边
  const double bound = std::cos(0.75 * CGAL_PI);

  // ========== 第一步：无约束连通分量 ==========
  std::vector<face_descriptor> cc;
  face_descriptor fd = *faces(mesh).first;
  PMP::connected_component(fd,
      mesh,
      std::back_inserter(cc)); // 提取 fd 所在连通分量的所有面

  std::cerr << "Connected components without edge constraints" << std::endl;
  std::cerr << cc.size() << " faces in the CC of " << fd << std::endl;

  // 也可以通过 property_map 标记而非用容器收集
  typedef Mesh::Property_map<face_descriptor, bool> F_select_map;
  F_select_map fselect_map =
    mesh.add_property_map<face_descriptor, bool>("f:select", false).first;
  PMP::connected_component(fd,
      mesh,
      boost::make_function_output_iterator(Put_true<F_select_map>(fselect_map)));


  // ========== 第二步：二面角约束连通分量 ==========
  std::cerr << "\nConnected components with edge constraints (dihedral angle < 3/4 pi)" << std::endl;
  Mesh::Property_map<face_descriptor, std::size_t> fccmap =
    mesh.add_property_map<face_descriptor, std::size_t>("f:CC").first;
  // 尖锐边作为分割边界，跨越尖锐边的面不属于同一连通分量
  std::size_t num = PMP::connected_components(mesh,
      fccmap,
      CGAL::parameters::edge_is_constrained_map(Constraint<Mesh>(mesh, bound)));

  std::cerr << "- The graph has " << num << " connected components (face connectivity)" << std::endl;
  typedef std::map<std::size_t/*index of CC*/, unsigned int/*nb*/> Components_size;
  Components_size nb_per_cc;
  for(face_descriptor f : faces(mesh)){
    nb_per_cc[ fccmap[f] ]++;
  }
  for(const Components_size::value_type& cc : nb_per_cc){
    std::cout << "\t CC #" << cc.first
              << " is made of " << cc.second << " faces" << std::endl;
  }

  // ========== 第三步：小碎片过滤 ==========
  std::cerr << "- We keep only components which have at least 4 faces" << std::endl;
  PMP::keep_large_connected_components(mesh,
      4, // 删除面数 < 4 的小碎片
      CGAL::parameters::edge_is_constrained_map(Constraint<Mesh>(mesh, bound)));

  // 仅保留最大的 2 个连通分量
  std::cerr << "- We keep the two largest components" << std::endl;
  PMP::keep_largest_connected_components(mesh,
      2, // 保留 top-2 分量
      CGAL::parameters::edge_is_constrained_map(Constraint<Mesh>(mesh, bound)));

  return 0;
}
