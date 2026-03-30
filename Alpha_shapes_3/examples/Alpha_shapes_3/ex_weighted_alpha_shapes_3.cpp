/**
 * @file ex_weighted_alpha_shapes_3.cpp
 * @brief 加权 Alpha Shape 示例（技术点 2.2.1 包面算法基础）
 *
 * 【功能概述】
 *   构建加权点集（Weighted_point = 球心 + 半径²）的 Alpha Shape。
 *   加权版本基于 Regular Triangulation（而非 Delaunay），
 *   alpha=0 时其边界对偶为加权点的并集边界。
 *
 * 【运行方式】
 *   ex_weighted_alpha_shapes_3
 *   - 无命令行参数，数据硬编码（5 个加权点模拟小分子）
 *   - 输出：0-shape 的内部四面体、边界面、奇异边数量
 *
 * 【核心概念】
 *   - Weighted_point(p, w)：w 为权重（球半径的平方），不同点的权重实现局部可变偏置
 *   - GENERAL 模式：保留所有单纯形分类（含奇异边/点），比 REGULARIZED 更详细
 *   - 0-shape：alpha=0 时的形状，对偶为加权点并集的边界
 *
 * 【对应技术点】
 *   2.2.1 包面核心算法 - 加权偏置距离、局部可变包面控制
 */
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>

#include <CGAL/Alpha_shape_3.h>
#include <CGAL/Alpha_shape_cell_base_3.h>
#include <CGAL/Alpha_shape_vertex_base_3.h>
#include <CGAL/Regular_triangulation_3.h>

#include <iostream>
#include <list>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;

typedef CGAL::Regular_triangulation_vertex_base_3<K>        Rvb;
typedef CGAL::Alpha_shape_vertex_base_3<K,Rvb>              Vb;

typedef CGAL::Regular_triangulation_cell_base_3<K>          Rcb;
typedef CGAL::Alpha_shape_cell_base_3<K,Rcb>                Cb;

typedef CGAL::Triangulation_data_structure_3<Vb,Cb>         Tds;
typedef CGAL::Regular_triangulation_3<K,Tds>                Triangulation_3;
typedef CGAL::Alpha_shape_3<Triangulation_3>                Alpha_shape_3;

typedef Alpha_shape_3::Cell_handle                          Cell_handle;
typedef Alpha_shape_3::Vertex_handle                        Vertex_handle;
typedef Alpha_shape_3::Facet                                Facet;
typedef Alpha_shape_3::Edge                                 Edge;
typedef Triangulation_3::Weighted_point                     Weighted_point;
typedef Triangulation_3::Bare_point                         Bare_point;

int main()
{
  std::list<Weighted_point> lwp;

  // ========== 输入：5 个加权点模拟小分子 ==========
  // Weighted_point(球心, 权重=半径²)：前 4 个球半径=2，第 5 个半径=1
  lwp.push_back(Weighted_point(Bare_point( 1, -1, -1), 4));
  lwp.push_back(Weighted_point(Bare_point(-1,  1, -1), 4));
  lwp.push_back(Weighted_point(Bare_point(-1, -1,  1), 4));
  lwp.push_back(Weighted_point(Bare_point( 1,  1,  1), 4));
  lwp.push_back(Weighted_point(Bare_point( 2,  2,  2), 1)); // 较小的球

  // ========== 构建加权 Alpha Shape ==========
  // GENERAL 模式 + alpha=0：提取加权点并集的边界
  Alpha_shape_3  as(lwp.begin(), lwp.end(), 0, Alpha_shape_3::GENERAL);

  // ========== 探索 0-shape：加权点并集边界的对偶 ==========
  std::list<Cell_handle> cells;   // 内部四面体
  std::list<Facet>       facets;  // 边界面片
  std::list<Edge>        edges;   // 奇异边
  // INTERIOR：完全在形状内部的四面体
  as.get_alpha_shape_cells(std::back_inserter(cells),
                           Alpha_shape_3::INTERIOR);
  // REGULAR + SINGULAR：边界上的正则/奇异面片
  as.get_alpha_shape_facets(std::back_inserter(facets),
                            Alpha_shape_3::REGULAR);
  as.get_alpha_shape_facets(std::back_inserter(facets),
                            Alpha_shape_3::SINGULAR);
  // SINGULAR：奇异边（连接两个不重叠的球）
  as.get_alpha_shape_edges(std::back_inserter(edges),
                           Alpha_shape_3::SINGULAR);
  std::cout << " The 0-shape has : " << std::endl;
  std::cout << cells.size() << " interior tetrahedra" << std::endl;
  std::cout << facets.size() << " boundary facets" << std::endl;
  std::cout << edges.size()  << " singular edges" << std::endl;
  return 0;
}
