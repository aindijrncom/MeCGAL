/**
 * @file pause_and_resume_wrapping.cpp
 * @brief 暂停/恢复包面示例（技术点 2.3.3 质量优化 - 渐进式处理）
 *
 * 【功能概述】
 *   演示如何通过自定义 Visitor 在运行时中断包面过程，导出中间结果，
 *   然后从上次状态恢复继续包面。适用于大模型限时处理、渐进式预览等场景。
 *
 * 【核心机制】
 *   - Interrupter_visitor：继承 Wrapping_default_visitor，通过 go_further() 回调
 *     在计时超时后返回 false 来暂停包面
 *   - CGAL_AW3_USE_SORTED_PRIORITY_QUEUE 宏：启用排序优先队列（BFS），
 *     使中间结果更均匀有用（默认是 LIFO/DFS，中间结果可能不完整）
 *   - refine_triangulation(true)：告诉算法从上次状态继续，而非从头开始
 *
 * 【运行方式】
 *   pause_and_resume_wrapping [输入.off] [relative_alpha] [relative_offset]
 *   - 默认输入：meshes/armadillo.off
 *   - 默认参数：relative_alpha=随机(150~200), relative_offset=600
 *   - 输出：stopped_1.off、stopped_2.off（中间状态）、resumed_*.off（最终结果）
 *   - 自动对比恢复结果与一次性结果是否一致
 *
 * 【对应技术点】
 *   2.3.3 质量优化 - 渐进式优化 / 限时处理 / 中断恢复
 */
// ========== 排序队列宏开关 ==========
// 默认算法用 LIFO（深度优先/DFS），中间结果可能“挖得很深但还没铺开”
// 启用这个宏后改为排序优先队列（BFS），中间结果更均匀可用，但更慢
#define CGAL_AW3_USE_SORTED_PRIORITY_QUEUE

#include "output_helper.h"

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <CGAL/alpha_wrap_3.h>
#include <CGAL/IO/polygon_soup_io.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Random.h>
#include <CGAL/Timer.h>

#include <iostream>
#include <string>

namespace AW3 = CGAL::Alpha_wraps_3;
namespace PMP = CGAL::Polygon_mesh_processing;

using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point_3 = K::Point_3;

using Points = std::vector<Point_3>;
using Face = std::array<std::size_t, 3>;
using Faces = std::vector<Face>;

using Mesh = CGAL::Surface_mesh<Point_3>;
using face_descriptor = boost::graph_traits<Mesh>::face_descriptor;

// ========== 自定义 Visitor：用于中断包面 ==========
// 继承 Wrapping_default_visitor，通过重写 go_further() 实现计时中断
struct Interrupter_visitor
  : public AW3::internal::Wrapping_default_visitor
{
  using Base = AW3::internal::Wrapping_default_visitor;

  CGAL::Real_timer timer;     // 内部计时器
  double max_time = -1;       // 最大允许时间（秒），-1 表示不限制

public:
  void set_max_time(double t) { max_time = t; } // 设置超时时间

public:
  // 包面开始时的回调 — 启动计时器
  template <typename AlphaWrapper>
  void on_flood_fill_begin(const AlphaWrapper&)
  {
    std::cout << "Starting timer..." << std::endl;
    timer.start();
  }

  // 每次细化迭代时的回调 — 超时则返回 false 暂停
  template <typename Wrapper>
  bool go_further(const Wrapper&)
  {
    if(timer.time() > max_time)
    {
      timer.stop();
      std::cout << "Paused after " << timer.time() << " s." << std::endl;
      return false;
    }

    return true;
  }
};

int main(int argc, char** argv)
{
  std::cout.precision(17);
  std::cerr.precision(17);

  CGAL::Random rng;
  std::cout << "Random seed = " << rng.get_seed() << std::endl;

  // ========== 第一步：读取面片汤输入 ==========
  const std::string filename = (argc > 1) ? argv[1] : CGAL::data_file_path("meshes/armadillo.off");

  // 读取三角面片汤
  Points points;
  Faces faces;
  if(!CGAL::IO::read_polygon_soup(filename, points, faces) || faces.empty())
  {
    std::cerr << "Invalid soup input: " << filename << std::endl;
    return EXIT_FAILURE;
  }

  std::cout << "Input: " << points.size() << " points, " << faces.size() << " faces" << std::endl;

  // ========== 第二步：计算参数 ==========
  // 注意：这里用随机 alpha 来测试暂停/恢复的一致性
  const double relative_alpha = (argc > 2) ? std::stod(argv[2]) : rng.get_double(150., 200.);
  const double relative_offset = (argc > 3) ? std::stod(argv[3]) : 600.;
  std::cout << "relative_alpha = " << relative_alpha << std::endl;

  CGAL::Bbox_3 bbox;
  for(const Point_3& p : points)
    bbox += p.bbox();

  const double diag_length = std::sqrt(CGAL::square(bbox.xmax() - bbox.xmin()) +
                                       CGAL::square(bbox.ymax() - bbox.ymin()) +
                                       CGAL::square(bbox.zmax() - bbox.zmin()));

  const double alpha = diag_length / relative_alpha;
  const double offset = diag_length / relative_offset;

  // ========== 第三步：构建 Oracle 和包面器 ==========
  using Oracle = CGAL::Alpha_wraps_3::internal::Triangle_soup_oracle<K>;
  Oracle oracle(alpha);  // 传入 alpha 以启用排序优先队列
  oracle.add_triangle_soup(points, faces, CGAL::parameters::default_values());
  CGAL::Alpha_wraps_3::internal::Alpha_wrapper_3<Oracle> aw3(oracle); // 创建包面器

  // ========== 第四步：三次包面（暂停 → 恢复 → 完成）==========
  // --- 第 1 次：包面 1 秒后暂停 ---
  Interrupter_visitor interrupter;
  interrupter.set_max_time(1.); // 设置 1 秒超时

  Mesh wrap;
  aw3(alpha, offset, wrap, CGAL::parameters::visitor(interrupter)); // visitor 控制中断
  std::cout << ">>> The current wrap has " << num_vertices(wrap) << " vertices" << std::endl;
  CGAL::IO::write_polygon_mesh("stopped_1.off", wrap, CGAL::parameters::stream_precision(17)); // 保存中间状态 1

  // --- 第 2 次：从上次状态恢复，再包 2 秒 ---
  interrupter.set_max_time(2.); // 延长超时
  // refine_triangulation(true) = 从上次状态继续，而非重头开始
  aw3(alpha, offset, wrap, CGAL::parameters::visitor(interrupter)
                                            .refine_triangulation(true));
  std::cout << ">>> The current wrap has " << num_vertices(wrap) << " vertices" << std::endl;
  CGAL::IO::write_polygon_mesh("stopped_2.off", wrap, CGAL::parameters::stream_precision(17)); // 保存中间状态 2

  // --- 第 3 次：从上次状态恢复，不设 Visitor，让它跑完 ---
  aw3(alpha, offset, wrap, CGAL::parameters::refine_triangulation(true)); // 无 visitor = 跑到底
  std::cout << ">>> The final (resumed) wrap has " << num_vertices(wrap) << " vertices" << std::endl;
  std::string output_name = generate_output_name(filename, relative_alpha, relative_offset);
  std::cout << "Writing to " << "resumed_" + output_name << std::endl;
  CGAL::IO::write_polygon_mesh("resumed_" + output_name, wrap, CGAL::parameters::stream_precision(17));

  // ========== 第五步：对比验证 — 恢复结果 vs 一次性结果 ==========
  // 重新从头做一遍包面，用于验证暂停/恢复是否产生完全相同的结果
  Mesh single_pass_wrap;
  CGAL::alpha_wrap_3(points, faces, alpha, offset, single_pass_wrap);
  std::cout << ">>> The final (from scratch) wrap has " << num_vertices(single_pass_wrap) << " vertices" << std::endl;

  output_name = generate_output_name(filename, relative_alpha, relative_offset);
  std::cout << "Writing to " << output_name << std::endl;
  CGAL::IO::write_polygon_mesh(output_name, single_pass_wrap, CGAL::parameters::stream_precision(17));

  // 用 match_faces 对比两个网格是否一致（面片级别的匹配）
  std::vector<std::pair<face_descriptor, face_descriptor> > common;   // 两者共有的面
  std::vector<face_descriptor> m1_only;  // 只在恢复结果中
  std::vector<face_descriptor> m2_only;  // 只在一次性结果中
  PMP::match_faces(wrap, single_pass_wrap,
                   std::back_inserter(common),
                   std::back_inserter(m1_only),
                   std::back_inserter(m2_only));
  if(!m1_only.empty() || !m2_only.empty())
  {
    std::cerr << "Error: The two wraps should have been identical!" << std::endl;
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
