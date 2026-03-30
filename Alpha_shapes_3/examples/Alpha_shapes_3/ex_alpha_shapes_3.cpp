/**
 * @file ex_alpha_shapes_3.cpp
 * @brief 3D Alpha Shape 构建示例（技术点 2.2.1 包面算法理论基础）
 *
 * 【功能概述】
 *   从三维点集构建 Alpha Shape（基于 Delaunay 三角剖分），
 *   自动计算使点集形成单个连通分量的最优 alpha 值。
 *   Alpha Shape 是 Alpha Wrap 的理论基础，提供“哪些单纯形属于形状”的分类。
 *
 * 【运行方式】
 *   ex_alpha_shapes_3
 *   - 输入：data/bunny_1000（1000 个点的 bunny 点云）
 *   - 无命令行参数，数据硬编码
 *   - 输出：最优 alpha 值 + 连通分量数
 *
 * 【核心概念】
 *   - Alpha Shape：通过参数 alpha 控制的形状描述，alpha 越小边界越紧
 *   - REGULARIZED 模式：默认模式，只保留正则化后的单纯形（无悬挂边/点）
 *   - find_optimal_alpha(1)：找到使形状恰好有1个连通分量的最小 alpha
 *
 * 【对应技术点】
 *   2.2.1 包面核心算法 - Alpha Shape 理论基础、点集形状描述
 */
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Alpha_shape_3.h>
#include <CGAL/Alpha_shape_cell_base_3.h>
#include <CGAL/Alpha_shape_vertex_base_3.h>
#include <CGAL/Delaunay_triangulation_3.h>

#include <cassert>
#include <fstream>
#include <list>

// ========== 类型定义 ==========
typedef CGAL::Exact_predicates_inexact_constructions_kernel Gt; // 几何核

typedef CGAL::Alpha_shape_vertex_base_3<Gt>          Vb;  // Alpha Shape 特化顶点基类
typedef CGAL::Alpha_shape_cell_base_3<Gt>            Fb;  // Alpha Shape 特化单元基类
typedef CGAL::Triangulation_data_structure_3<Vb,Fb>  Tds; // 数据结构
typedef CGAL::Delaunay_triangulation_3<Gt,Tds>       Triangulation_3; // Delaunay 三角剖分
typedef CGAL::Alpha_shape_3<Triangulation_3>         Alpha_shape_3;   // Alpha Shape

typedef Gt::Point_3                                  Point;          // 三维点
typedef Alpha_shape_3::Alpha_iterator                Alpha_iterator; // alpha 值迭代器

int main()
{
  std::list<Point> lp;

  // ========== 第一步：读取点云 ==========
  std::ifstream is("data/bunny_1000"); // bunny 点云（1000 点）
  int n;
  is >> n;
  std::cout << "Reading " << n << " points " << std::endl;
  Point p;
  for( ; n>0 ; n--)
  {
    is >> p;
    lp.push_back(p);
  }

  // ========== 第二步：构建 Alpha Shape ==========
  // 默认 REGULARIZED 模式：去除悬挂边/点，只保留正则化单纯形
  Alpha_shape_3 as(lp.begin(),lp.end());
  std::cout << "Alpha shape computed in REGULARIZED mode by default" << std::endl;

  // ========== 第三步：找最优 alpha 值 ==========
  // find_optimal_alpha(1)：找到使形状恰好有1个连通分量的最小 alpha
  Alpha_iterator opt = as.find_optimal_alpha(1);
  std::cout << "Optimal alpha value to get one connected component is " << *opt << std::endl;

  as.set_alpha(*opt); // 设置 alpha 并验证
  assert(as.number_of_solid_components() == 1); // 断言确实只有1个连通分量

  return 0;
}
