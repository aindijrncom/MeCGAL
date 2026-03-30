/**
 * @file mesh_and_remesh_polyhedral_domain_with_features.cpp
 * @brief 特征约束 Mesh_3 + 四面体重网格化管线示例（技术点 2.2.2/2.3.2/2.3.3）
 *
 * 【功能概述】
 *   演示了完整的 Mesh_3 → 四面体重网格化管线：
 *   1. detect_features() 检测特征边
 *   2. make_mesh_3() 生成体积网格 (C3t3)
 *   3. convert_to_triangulation_3() 提取约束边
 *   4. tetrahedral_isotropic_remeshing() 优化（保持特征线）
 *
 * 【运行方式】
 *   mesh_and_remesh [...] [输入.off] [iterations]
 *   - 默认输入：meshes/fandisk.off，5 轮迭代
 *   - 输出：out_remeshed.mesh (MEDIT 格式)
 *
 * 【对应技术点】
 *   2.2.2 边界条件继承 + 2.3.2 后处理 + 2.3.3 质量优化
 */
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Mesh_triangulation_3.h>
#include <CGAL/Mesh_complex_3_in_triangulation_3.h>
#include <CGAL/Mesh_criteria_3.h>

#include <CGAL/Surface_mesh.h>
#include <CGAL/Polyhedral_mesh_domain_with_features_3.h>

#include <CGAL/make_mesh_3.h>
#include <CGAL/tetrahedral_remeshing.h>

#include <CGAL/property_map.h>
#include <CGAL/IO/File_medit.h>

#include <string>
#include <unordered_set>

// Domain
using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Surface_mesh = CGAL::Surface_mesh<K::Point_3>;
using Mesh_domain = CGAL::Polyhedral_mesh_domain_with_features_3<K, Surface_mesh>;

#ifdef CGAL_CONCURRENT_MESH_3
using Concurrency_tag = CGAL::Parallel_if_available_tag;
#else
using Concurrency_tag = CGAL::Sequential_tag;
#endif

// Triangulation
using Tr = CGAL::Mesh_triangulation_3<Mesh_domain, CGAL::Default, Concurrency_tag>::type;
using C3t3 = CGAL::Mesh_complex_3_in_triangulation_3<
  Tr, Mesh_domain::Corner_index, Mesh_domain::Curve_index>;

// Criteria
using Mesh_criteria = CGAL::Mesh_criteria_3<Tr>;

// Triangulation for Remeshing
using Triangulation_3 = CGAL::Triangulation_3<Tr::Geom_traits,
                                              Tr::Triangulation_data_structure>;
using Vertex_handle = Triangulation_3::Vertex_handle;
using Vertex_pair = std::pair<Vertex_handle, Vertex_handle>;
using Constraints_set = std::unordered_set<Vertex_pair, boost::hash<Vertex_pair>>;
using Constraints_pmap = CGAL::Boolean_property_map<Constraints_set>;

// To avoid verbose function and named parameters call
using namespace CGAL::parameters;

int main(int argc, char* argv[])
{
  const std::string fname = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/fandisk.off");
  const int nb_iter = (argc > 2) ? atoi(argv[2]) : 5;

  std::ifstream input(fname);
  Surface_mesh mesh;

  std::string filename(fname);
  input >> mesh;
  if (input.fail()) {
    std::cerr << "Error: Cannot read file " << fname << std::endl;
    return EXIT_FAILURE;
  }

  if (!CGAL::is_triangle_mesh(mesh)) {
    std::cerr << "Input geometry is not triangulated." << std::endl;
    return EXIT_FAILURE;
  }

  // ========== 第一步：构建域并检测特征 ==========
  Mesh_domain domain(mesh);
  domain.detect_features(); // 自动检测尖锐边和角点

  // ========== 第二步：设置网格生成的质量标准 ==========
  const double size = 0.072; // 目标边长
  Mesh_criteria criteria(edge_size = size,         // 特征边长
                         facet_angle = 25,          // 最小面片角度约束
                         facet_size = size,         // 最大面片尺寸
                         facet_distance = 0.1 * size, // 面片与表面的距离偏差
                         cell_radius_edge_ratio = 2,  // 单元卫测比
                         cell_size = size);           // 最大单元尺寸

  // ========== 第三步：生成体积网格 ==========
  // no_perturb() + no_exude()：跳过优化步骤（由重网格化完成）
  C3t3 c3t3 = CGAL::make_mesh_3<C3t3>(domain, criteria, no_perturb(), no_exude());

  // 提取约束边（特征线）
  Constraints_set constraints;
  Constraints_pmap constraints_pmap(constraints);

  // C3t3 → Triangulation_3 转换，同时提取约束边信息
  Triangulation_3 tr = CGAL::convert_to_triangulation_3(std::move(c3t3),
    edge_is_constrained_map(constraints_pmap));

  // ========== 第四步：四面体等距重网格化 ==========
  // 约束边在重网格化过程中保持不动，保证特征线完整性
  CGAL::tetrahedral_isotropic_remeshing(tr, size,
    number_of_iterations(nb_iter)
    .edge_is_constrained_map(constraints_pmap));

  std::ofstream out("out_remeshed.mesh");
  CGAL::IO::write_MEDIT(out, tr);
  out.close();

  return EXIT_SUCCESS;
}
