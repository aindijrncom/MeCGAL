/**
 * @file volumetric_wrap.cpp
 * @brief 的体积网格包面 + 四面体重网格化管线示例（技术点 2.3.3 质量优化）
 *
 * 【功能概述】
 *   演示了一条完整的从表面包面到体积网格优化的管线：
 *   1. Alpha Wrap 生成表面包面
 *   2. 提取内部 Delaunay 三角剖分（四面体）
 *   3. 标记内/外域 + 边界面
 *   4. tetrahedral_isotropic_remeshing 优化体积网格质量
 *
 * 【核心机制】
 *   - 三层嵌套基类栈：
 *     Remeshing_*_base_3 < Simplicial_mesh_*_base_3 < Alpha_wrap_triangulation_*_base_3
 *     同时满足 Alpha Wrap、Mesh_3 和 Tetrahedral Remeshing 三者的约束
 *   - 目标边长 l = sqrt(8/3) * alpha（正四面体外接球半径为 alpha 时的边长）
 *
 * 【运行方式】
 *   volumetric_wrap [输入.off] [relative_alpha] [relative_offset]
 *   - 默认输入：meshes/bull.off
 *   - 默认参数：relative_alpha=20, relative_offset=600
 *   - 输出：{basename}_{alpha}_{offset}.off（表面）+ before/after_remeshing.mesh（体积）
 *
 * 【对应技术点】
 *   2.3.3 质量优化 - 体积网格生成 + 四面体等距重网格化
 */
#include "output_helper.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/alpha_wrap_3.h>

#include <CGAL/tetrahedral_remeshing.h>
#include <CGAL/Tetrahedral_remeshing/Remeshing_cell_base_3.h>
#include <CGAL/Tetrahedral_remeshing/Remeshing_vertex_base_3.h>
#include <CGAL/Simplicial_mesh_cell_base_3.h>
#include <CGAL/Simplicial_mesh_vertex_base_3.h>

#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/Polygon_mesh_processing/IO/polygon_mesh_io.h>
#include <CGAL/property_map.h>
#include <CGAL/Real_timer.h>

#include <CGAL/Delaunay_triangulation_3.h>
#include <CGAL/draw_triangulation_3.h>

#include <CGAL/IO/Triangulation_off_ostream_3.h>
#include <CGAL/IO/File_medit.h>

#include <iostream>
#include <string>

namespace PMP = CGAL::Polygon_mesh_processing;
namespace AW3i = CGAL::Alpha_wraps_3::internal;

// ========== 类型定义 ==========
using K = CGAL::Exact_predicates_inexact_constructions_kernel; // 精确谓词核
using Point_3 = K::Point_3;

using Points = std::vector<Point_3>;        // 顶点数组
using Face = std::array<std::size_t, 3>;    // 三角面片
using Faces = std::vector<Face>;            // 面片数组

using Mesh = CGAL::Surface_mesh<Point_3>;   // 表面网格输出

// ========== 三层嵌套基类栈（核心难点）==========
// AW3 使用用户提供的三角剖分，因此必须显式构造 Gt 栈
using Gtb = AW3i::Alpha_wrap_AABB_geom_traits<K>;                    // 提供 Ball_3
using Gt = CGAL::Robust_circumcenter_filtered_traits_3<Gtb>;         // 更稳定的非精确构造

// 顶点基类栈：每层满足不同组件的 concept 要求
using Vbbb = AW3i::Alpha_wrap_triangulation_vertex_base_3<K>;                          // 最内层：AW3 要求
using Vbb = CGAL::Simplicial_mesh_vertex_base_3<K, int, int, int, int, Vbbb>;          // 中间层：Mesh_3 要求
using Vb = CGAL::Tetrahedral_remeshing::Remeshing_vertex_base_3<K, Vbb>;               // 最外层：重网格化要求

// 单元基类栈（同样三层）
using Cbbb = AW3i::Alpha_wrap_triangulation_cell_base_3<K>;                            // 最内层：AW3
using Cbb = CGAL::Simplicial_mesh_cell_base_3<K, int, int, Cbbb>;                      // 中间层：Mesh_3
using Cb = CGAL::Tetrahedral_remeshing::Remeshing_cell_base_3<K, Cbb>;                 // 最外层：重网格化

using Tds = CGAL::Triangulation_data_structure_3<Vb, Cb>; // 组装 TDS

using Delaunay_triangulation = CGAL::Delaunay_triangulation_3<Gt, Tds, CGAL::Fast_location>; // DT3 + 快速定位

// Fast_location 会做 rebind，必须显式提取土层 Triangulation_3 类型
using Triangulation = CGAL::Triangulation_3<typename Delaunay_triangulation::Geom_traits,
                                            typename Delaunay_triangulation::Triangulation_data_structure>;

using Facet = Triangulation::Facet;

int main(int argc, char** argv)
{
  // ========== 第一步：读取面片汤 ==========
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/bull.off");
  std::cout << "Reading " << filename << "..." << std::endl;

  Points points;
  Faces faces;
  if(!CGAL::IO::read_polygon_soup(filename, points, faces) || faces.empty())
  {
    std::cerr << "Invalid input:" << filename << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Input: " << points.size() << " vertices, " << faces.size() << " faces" << std::endl;

  // ========== 第二步：计算参数 ==========
  const double relative_alpha = (argc > 2) ? std::stod(argv[2]) : 20.;
  const double relative_offset = (argc > 3) ? std::stod(argv[3]) : 600.;

  CGAL::Bbox_3 bbox;
  for(const Point_3& p : points)
    bbox += p.bbox();

  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));

  const double alpha = diag_length / relative_alpha;
  const double offset = diag_length / relative_offset;
  std::cout << "alpha: " << alpha << ", offset: " << offset << std::endl;

  // ========== 第三步：执行 Alpha Wrap 包面 ==========
  CGAL::Real_timer t;
  t.start();

  using Oracle = CGAL::Alpha_wraps_3::internal::Triangle_soup_oracle<K>;

  Oracle oracle(K{});
  oracle.add_triangle_soup(points, faces, CGAL::parameters::default_values());

  // 注意：这里显式传入 Delaunay_triangulation 类型，以便后续提取内部四面体
  CGAL::Alpha_wraps_3::internal::Alpha_wrapper_3<Oracle, Delaunay_triangulation> aw3(oracle);
  Mesh wrap; // 表面包面结果
  aw3(alpha, offset, wrap);

  t.stop();
  std::cout << "Result: " << num_vertices(wrap) << " vertices, " << num_faces(wrap) << " faces" << std::endl;
  std::cout << "Took " << t.time() << " s." << std::endl;

  // ========== 第四步：提取内部四面体并标记内/外域 ==========
  auto dt = aw3.triangulation(); // 获取底层 Delaunay 三角剖分

  // 保存表面包面
  const std::string output_name = generate_output_name(filename, relative_alpha, relative_offset);
  std::cout << "Writing to " << output_name << std::endl;
  CGAL::IO::write_polygon_mesh(output_name, wrap, CGAL::parameters::stream_precision(17));

  // 从包面器提取底层三角剖分，拷贝一份以便修改
  const Delaunay_triangulation& aw3_dt = aw3.triangulation();
  const Triangulation& aw3_tr = static_cast<const Triangulation&>(aw3_dt);
  Triangulation tr = aw3_tr; // 有意拷贝，避免修改原始包面器状态

  std::cout << "BEFORE: " << tr.number_of_vertices() << " vertices, " << tr.number_of_cells() << " cells" << std::endl;

  // 标记所有顶点维度为 3（体内部）
  // Set up the c3t3 information
  for(auto v : tr.finite_vertex_handles())
    v->set_dimension(3);

  // 标记单元的内/外域编号：0=外部（1=内部）
  for(auto c : tr.finite_cell_handles())
  {
    if(c->is_outside())
      c->set_subdomain_index(0);  // 外部单元 -> 不参与重网格化
    else
      c->set_subdomain_index(1);  // 内部单元 -> 参与重网格化

    // 如果相邻单元的内/外状态不同，则共享面是边界面
    for(int i=0; i<4; ++i)
    {
      if(c->neighbor(i)->is_outside() != c->is_outside())
      {
        c->set_surface_patch_index(i, 1);     // 标记为边界面
        for(int j=1; j<4; ++j)
          c->vertex((i+j)%4)->set_dimension(2); // 边界面顶点维度改为 2（表面上）
      }
    }
  }

  // 输出重网格化前的体积网格（MEDIT .mesh 格式）
  std::ofstream out_before("before_remeshing.mesh");
  CGAL::IO::write_MEDIT(out_before, tr);

  // ========== 第五步：四面体等距重网格化 ==========
  // 目标边长 l = sqrt(8/3) * alpha
  // 几何含义：如果正四面体的外接球半径等于 alpha，则其边长 = l
  const double l = 1.6329931618554521 * alpha; // sqrt(8/3)

  // 执行 5 轮等距重网格化，不移动边界顶点
  CGAL::tetrahedral_isotropic_remeshing(tr, l,
                                        CGAL::parameters::remesh_boundaries(false)
                                                         .number_of_iterations(5));

  std::cout << "AFTER: " << tr.number_of_vertices() << " vertices, " << tr.number_of_cells() << " cells" << std::endl;

  // 输出重网格化后的体积网格
  std::ofstream out_after("after_remeshing.mesh");
  CGAL::IO::write_MEDIT(out_after, tr);

  return EXIT_SUCCESS;
}
