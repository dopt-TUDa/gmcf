// -*- C++ -*-
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                           */
/*    This file is part of the program RODES                                 */
/*                                                                           */
/*    an implementation of a Column Generation approach to solve the         */
/*    Generalized Min Cost Flow problem.                                     */
/*                                                                           */
/*    Copyright (C) 2024-  Discrete Optimization Group, TU Darmstadt         */
/*                                                                           */
/*                                                                           */
/*    Based on SCIP  --- Solving Constraint Integer Programs                 */
/*    Copyright (c) 2002-2024 Zuse Institute Berlin (ZIB)                    */
/*                                                                           */
/*    Both are licensed under the Apache License, Version 2.0.               */
/*                                                                           */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

/**@file   graph.h
 * @brief  BOOST data structure definitions
 * @author Marc Pfetsch
 * @author Jonas Alker
 */


#ifndef GRAPH_H
#define GRAPH_H

// turn of warning for boost (just for this file)
#pragma GCC diagnostic ignored "-Wshadow"

#include <boost/graph/graph_traits.hpp>
#include <boost/graph/adjacency_list.hpp>

#pragma GCC diagnostic warning "-Wshadow"



// define properties
enum vertex_supply_t               { vertex_supply };            //!< supply of node
enum edge_edgeindex_t              { edge_edgeindex };           //!< index of edge, used for finding correct capacity constraint
enum edge_pricercapacity_t         { edge_pricercapacity };      //!< capacity of edge in pricer, edge is ignored in dynamic programming if pricercapacity is zero
enum edge_pricercost_t             { edge_pricercost };          //!< cost of edge in pricing, should be filled with reasonable data before calling "dynamic programming"
enum edge_efficiency_t             { edge_efficiency };          //!< efficiency of edge, given by input data
enum edge_upperbound_t             { edge_upperbound };          //!< upperbound of edge, given by input data
enum edge_cost_t                   { edge_cost };                //!< cost of edge, given by input data

// tell boost about these properties
namespace boost
{
   BOOST_INSTALL_PROPERTY(vertex, supply);
   BOOST_INSTALL_PROPERTY(edge, edgeindex);
   BOOST_INSTALL_PROPERTY(edge, pricercapacity);
   BOOST_INSTALL_PROPERTY(edge, pricercost);
   BOOST_INSTALL_PROPERTY(edge, efficiency);
   BOOST_INSTALL_PROPERTY(edge, upperbound);
   BOOST_INSTALL_PROPERTY(edge, cost);
}

typedef boost::property<vertex_supply_t,       double>                                  VertexSupplyProperty;
typedef boost::property<edge_edgeindex_t,      size_t>                                  EdgeIndexProperty;
typedef boost::property<edge_pricercapacity_t, double, EdgeIndexProperty>               EdgePricercapacityProperty;
typedef boost::property<edge_pricercost_t,     double, EdgePricercapacityProperty>      EdgePricercostProperty;
typedef boost::property<edge_efficiency_t,     double, EdgePricercostProperty>          EdgeEfficiencyProperty;
typedef boost::property<edge_upperbound_t,     double, EdgeEfficiencyProperty>          EdgeUpperboundProperty;
typedef boost::property<edge_cost_t,           double, EdgeUpperboundProperty>          EdgeCostProperty;


/**@class Graph
 * @brief an directed graph
 */
typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::directedS, VertexSupplyProperty, EdgeCostProperty> Graph;

// useful typedefs
typedef boost::graph_traits<Graph>::vertex_descriptor  Vertex;
typedef boost::graph_traits<Graph>::edge_descriptor    Edge;
typedef boost::graph_traits<Graph>::vertex_iterator    VertexIterator;
typedef boost::graph_traits<Graph>::edge_iterator      EdgeIterator;
typedef boost::graph_traits<Graph>::out_edge_iterator  OutEdgeIterator;
typedef boost::graph_traits<Graph>::adjacency_iterator AdjacencyIterator;

#endif
