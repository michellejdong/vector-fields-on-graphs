# Exploring vector fields on graphs and their derivations

Michelle Jing Dong · Wolfram Winter School 2025

This Mathematica notebook explores how to define vector fields and scalar fields on graphs, drawing on the corresponding definitions for smooth manifolds. It computes discrete derivatives of scalar fields along vector fields and checks a discrete product rule with examples on grids and meshes.

## Open the notebook

[Open in Wolfram Cloud](https://www.wolframcloud.com/obj/23df3f34-3f9c-4340-bbc3-683d01649ec1) to explore the interactive notebook in your browser, or [download the Mathematica notebook](exploring-vector-fields-on-graphs.nb?raw=true). To run the examples in Mathematica, evaluate the input cells in order, starting with the **Code** section.

## Publication

Dong, Michelle Jing. “Exploring vector fields on graphs and their derivations.” *Wolfram Community*, Staff Picks, January 16, 2025. [Wolfram Community post](https://community.wolfram.com/t/wws25-exploring-vector-fields-on-graphs-and-their-derivations/25012)

## Acknowledgments

Thank you to Dugan Hammock and Utkarsh Bajaj for helping develop the topics and examples and guiding me through the project. I’m also grateful to Xerxes Arsiwalla for suggesting directions and helping improve the project.

## Read the notebook on GitHub

Open any section below to read the text and see the equations, Wolfram Language code, and saved outputs.

<img src="notebook-assets/output-24.png" width="360" alt="A random vector field on the discretized mesh">

*Random vector field on a discretized mesh.*

### Abstract

The purpose of the project is to explore vector fields and related definitions on the discrete graphs in comparison to definitions on the smooth manifolds. In particular we investigate defining vector fields and scalar fields on graphs programmatically, as well as taking discrete derivations of scalar fields along vector fields and computationally check the relation $f\nabla_x g + g\nabla_x f + \nabla_x f\,\nabla_x g \,{==}\, \nabla_x(fg)$.

<details>
<summary>Code</summary>

### RandomGraphVectorField

Generate a random vector field on a graph by assigning a directed edge to each vertex.

```wolfram
RandomGraphVectorField[graph_] :=
 Map[
    DirectedEdge[#, 
    RandomChoice[VertexOutComponent[graph, #, {1}]]] &,
    VertexList[graph]
  ]
```

### RandomGraphFunction

```wolfram
RandomGraphFunction[graph_, range_ : {0, 1}] :=
 AssociationThread[
    VertexList[graph],
    RandomReal[range, VertexCount[graph]]
  ]
```

### GraphFunctionPlot

```wolfram
GraphFunctionPlot[graph_, function_] :=
 Graph[
    graph,
    VertexStyle -> Normal[Map[ColorData["TemperatureMap"], function]]
  ]
```

### SmoothGraphVectorFieldVertex

To mimic the continuous systems, we want to compute a refined vector field for a vertex by considering the influences of its neighboring vertices and their associated vector field.

```wolfram
SmoothGraphVectorFieldVertex[graph_, vectorField_, vertex_] :=
 Module[{neighbors, neighborTargets, neighborDistancesFromTargets},
    neighbors = VertexOutComponent[graph, vertex, {1}];
    neighborTargets = 
   Lookup[Map[Apply[Rule], vectorField], neighbors];
    neighborDistancesFromTargets = 
   RandomChoice[
    MinimalBy[neighbors, 
     Function[neighbor, 
      Sum[GraphDistance[graph, neighbor, target], {target, 
        neighborTargets}]]]]
  ]
```

### SmoothGraphVectorField

Smooth the vector field defined on a graph

```wolfram
SmoothGraphVectorField[graph_, vectorField_] :=
 Table[
    {vertex, 
   SmoothGraphVectorFieldVertex[graph, vectorField, vertex]},
  {vertex, VertexList[graph]}
  ]
```

### GraphVectorFieldPlot

```wolfram
GraphVectorFieldPlot[graph_, vectorField_] :=
 Module[{vertices, coordinates, coordsLookup, sources, targets, 
   sourceCoords, targetCoords},
    vertices = VertexList[graph];
    coordinates = GraphEmbedding[graph];
    coordsLookup = AssociationThread[vertices, coordinates];
    sources = vectorField[[All, 1]];
    targets = vectorField[[All, 2]];
    sourceCoords = coordsLookup /@ sources;
    targetCoords = coordsLookup /@ targets;
    Show[
      graph,
      Graphics[{
          AbsoluteThickness[2],
          Arrowheads[.03],
          MapThread[
      Arrow@*Line@*List, {sourceCoords, 
       sourceCoords + .5 (targetCoords - sourceCoords)}]
        }]
    ]
  ]
```

### graphDerivation

Here we define derivations on the graph as it has been introduced in the last section.

```wolfram
graphDerivation[graph_, vectorField_, function_] :=
 Module[{sources, targets, sourceValues, targetValues},
    sources = vectorField[[All, 1]];
    targets = vectorField[[All, 2]];
    sourceValues = Lookup[function, sources];
    targetValues = Lookup[function, targets];
    AssociationThread[VertexList[graph], targetValues - sourceValues]
  ]
```

</details>

<details>
<summary>Exploring Vector Fields and Derivations on a Grid</summary>

We consider experimenting with the following definitions on the graph:

Definition (Vector Field)<br>We define vector field on the graph X: V -&gt; V, such that X(v) = w for (v, w) ∈ E thus we have X(v) in the neighborhood of the vertex v, X(v)∈ δ(v). The vertex field assigns each vertex to an outgoing edge.

For example,

```wolfram
g1 = GridGraph[{2, 2}, VertexLabels -> Automatic, 
  EdgeLabels -> {1 <-> 2 -> "X", 1 <-> 3 -> "Y"}, ImageSize -> 100]
```

<img src="notebook-assets/output-01.png" width="100" alt="A four-vertex grid with the edges labeled X and Y">

Thus we have $X(v_1) = v_2$, $Y(v_1) = v_3$

Definition (Function)<br>Assume we consider a graph G over a field K. Define function on the graph $f \colon V \to K$. <br>For example,

```wolfram
g2 = GridGraph[{2, 2}, 
    VertexLabels -> {1 -> 1, 2 -> 3, 3 -> 8, 4 -> 4}, 
  EdgeLabels -> {1 <-> 2 -> "X", 1 <-> 3 -> "Y"},
    ImageSize -> 100]
```

<img src="notebook-assets/output-02.png" width="100" alt="The grid with scalar field values at its vertices">

We thus have $f(v_1) = 1$, $f(v_2) = 4$, $f(v_3) = 8$, $f(v_4) = 2$. $f(X(v_1)) = f(v_2) = 3$, $f(Y(v_1)) = f(v_3) = 8$.

Definition (Weight Derivation)<br>The weighted derivation on the graph satisfies <br><img src="notebook-assets/equation-01.png" width="312" alt="Mathematical expression from the notebook">

For example, consider $D = \Delta_X$, for X in the above graph, which is the derivation with respect to vector field $X$ satisfies <img src="notebook-assets/equation-02.png" width="161" alt="Mathematical expression from the notebook">,

<img src="notebook-assets/equation-03.png" width="342" alt="Mathematical expression from the notebook">;<br><img src="notebook-assets/equation-04.png" width="340" alt="Mathematical expression from the notebook">.

We can show that this satisfies the condition <br><img src="notebook-assets/equation-05.png" width="270" alt="Mathematical expression from the notebook">. <br>For example,

<img src="notebook-assets/input-01.png" width="412" alt="Wolfram Language input from Exploring Vector Fields and Derivations on a Grid">

<img src="notebook-assets/output-03.png" width="100" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

<img src="notebook-assets/output-04.png" width="100" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

<img src="notebook-assets/output-05.png" width="100" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

Thus we have <img src="notebook-assets/equation-06.png" width="248" alt="Mathematical expression from the notebook">, <img src="notebook-assets/equation-07.png" width="254" alt="Mathematical expression from the notebook">. <br><img src="notebook-assets/equation-08.png" width="311" alt="Mathematical expression from the notebook"><br><img src="notebook-assets/equation-09.png" width="616" alt="Mathematical expression from the notebook"><br>Thus <img src="notebook-assets/equation-10.png" width="300" alt="Mathematical expression from the notebook">

We can find derivation-preserving operator. <br>For $D_1, D_2 \in \operatorname{Der}(A)$, we have <img src="notebook-assets/equation-11.png" width="152" alt="Mathematical expression from the notebook">. <br>For $D_1 = \Delta_X, D_2 = \Delta_Y$, we have <img src="notebook-assets/equation-12.png" width="215" alt="Mathematical expression from the notebook"><br>We thus have <img src="notebook-assets/equation-13.png" width="1044" alt="Mathematical expression from the notebook">.<br>Thus we <img src="notebook-assets/equation-14.png" width="196" alt="Mathematical expression from the notebook">. <br>For example, consider the same graph as before,<br><img src="notebook-assets/equation-15.png" width="452" alt="Mathematical expression from the notebook">.

Suppose we have a graph as below

```wolfram
Show[Graph[{1 <-> 2, 1 <-> 3, 1 <-> 4, 2 <-> 4, 3 <-> 4}, 
  VertexLabels -> Automatic, 
  EdgeLabels -> {1 <-> 2 -> "Y", 2 <-> 4 -> "X", 1 <-> 4 -> "Z", 
    3 <-> 4 -> "W", 1 <-> 3 -> "V"}, GraphLayout -> "GridEmbedding", 
  ImageSize -> 100], 
 Graphics[Text[Style["", 14], Scaled[{0.5, 0.5}]]]]
```

<img src="notebook-assets/output-06.png" width="100" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

Then we have $X \circ Y = Z$, which $X, Y, Z \colon V \to V$ are all vertex fields of the above graph. Thus we have <img src="notebook-assets/equation-16.png" width="182" alt="Mathematical expression from the notebook"> is another derivation over the vector field in the graph.

If we have a complete graph, such that for any two pairs of vertices in $V$, there are an edge between them,

```wolfram
Show[Graph[{1 <-> 2, 1 <-> 3, 1 <-> 4, 2 <-> 4, 3 <-> 4, 2 <-> 3}, 
  GraphLayout -> "GridEmbedding", ImageSize -> 100], 
 Graphics[Text[Style["", 14], Scaled[{0.5, 0.5}]]]]
```

<img src="notebook-assets/output-07.png" width="100" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

For any vector field $X, Y \in \operatorname{Vect}(G)$ we can find <img src="notebook-assets/equation-17.png" width="153" alt="Mathematical expression from the notebook">. Thus we have <img src="notebook-assets/equation-18.png" width="228" alt="Mathematical expression from the notebook"><br>Thus for any we can assign each vertices to any elements in $K$. Thus the equivalent of smooth functions on the graph is $K^n$ for graph with $n$ vertices, and $K^4$ in this case above.<br>However, when our graph is not complete, <img src="notebook-assets/equation-19.png" width="246" alt="Mathematical expression from the notebook"> is no longer surjective.

Again consider the graph below:

```wolfram
Show[Graph[{1 <-> 2, 1 <-> 3, 1 <-> 4, 2 <-> 4, 3 <-> 4}, 
  VertexLabels -> Automatic, 
  EdgeLabels -> {1 <-> 2 -> "Y", 2 <-> 4 -> "X", 1 <-> 4 -> "Z", 
    3 <-> 4 -> "W", 1 <-> 3 -> "U"}, GraphLayout -> "GridEmbedding", 
  ImageSize -> 100], 
 Graphics[Text[Style["", 14], Scaled[{0.5, 0.5}]]]]
```

<img src="notebook-assets/output-08.png" width="100" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

When consider $X \circ Y,\ W \circ U$, we can assign any element in $K$ in for $\Psi$ to be surjective.<br>However, we do not have much option considering $Y \circ U,\ X \circ W$.<br>Suppose there is $F = Y \circ U$, $\Delta_{Y \circ U} = \Delta_F$, and thus <img src="notebook-assets/equation-20.png" width="240" alt="Mathematical expression from the notebook">, $f(Y \circ U(v_3)) = f(F(v_3))$. The only vector fields in the neighborhood of $v_3$ are $U, W, 0 \colon V \to V$.<br>Suppose $Y \circ U = 0$, then we have $f(v_2) = f(v_3)$. We have $X \circ W$ also satisfies the condition, and $f(v_1), f(v_2)$ can be any value in $K$. In this case, <img src="notebook-assets/equation-21.png" width="71" alt="Mathematical expression from the notebook">. In case, we can consider that are folding the grid the vector field <img src="notebook-assets/equation-22.png" width="26" alt="Mathematical expression from the notebook">  ax an axis.

```wolfram
Show[Graph[{1 <-> 2, 1 <-> 3, 1 <-> 4, 2 <-> 4, 3 <-> 4}, 
  VertexLabels -> {1 -> b, 2 -> a, 3 -> a, 4 -> c}, 
  EdgeLabels -> {1 <-> 2 -> "Y", 2 <-> 4 -> "X", 1 <-> 4 -> "Z", 
    3 <-> 4 -> "W", 1 <-> 3 -> "U"}, GraphLayout -> "GridEmbedding", 
  ImageSize -> 100], 
 Graphics[Text[Style["", 14], Scaled[{0.5, 0.5}]]]]
```

<img src="notebook-assets/output-09.png" width="100" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

Suppose $Y \circ U = U$. Then we have<br> $f(v_2) = f(v_1)$, which we have $X \circ W = U$, or<br> $f(v_1) = f(v_3)$, which we have $X \circ W = Y$. <br>Suppose $Y \circ U = W$. Then we have <br> $f(v_2) = f(v_4)$, which we have $X \circ W = W$, or <br> $f(v_4) = f(v_3)$, which we have $X \circ W = X$.<br>In this cases, we are “shrinking “ an edge of the square to form a triangle which is a completed graph.

$5K^3 - 5K^2 + 3K^1$?

We can then consider pentagon with extra edges

```wolfram
Show[Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 
   1 <-> 3},(*Pentagon edges*)VertexLabels -> Automatic, 
  EdgeLabels -> {1 <-> 2 -> "X", 2 <-> 3 -> "Y", 3 <-> 4 -> "Z", 
    4 <-> 5 -> "W", 5 <-> 1 -> "U", 1 <-> 3 -> "A"}, 
  GraphLayout -> {"CircularEmbedding"},(*Ensures pentagon shape*)
  ImageSize -> 200], 
 Graphics[Text[Style["", 14, Bold], Scaled[{0.5, 0.9}]]]]
```

<img src="notebook-assets/output-10.png" width="200" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

```wolfram
Show[Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 1 <-> 3, 
   1 <-> 4},(*Pentagon edges*)VertexLabels -> Automatic, 
  EdgeLabels -> {1 <-> 2 -> "X", 2 <-> 3 -> "Y", 3 <-> 4 -> "Z", 
    4 <-> 5 -> "W", 5 <-> 1 -> "U", 1 <-> 3 -> "A", 1 <-> 4 -> "B"}, 
  GraphLayout -> {"CircularEmbedding"},(*Ensures pentagon shape*)
  ImageSize -> 200], 
 Graphics[Text[Style["", 14, Bold], Scaled[{0.5, 0.9}]]]]
```

<img src="notebook-assets/output-11.png" width="200" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

```wolfram
Show[Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 1 <-> 3, 
   1 <-> 4,  2 <-> 4},(*Pentagon edges*)VertexLabels -> Automatic, 
  EdgeLabels -> {1 <-> 2 -> "X", 2 <-> 3 -> "Y", 3 <-> 4 -> "Z", 
    4 <-> 5 -> "W", 5 <-> 1 -> "U", 1 <-> 3 -> "A", 1 <-> 4 -> "B", 
    2 <-> 4 -> "C"}, 
  GraphLayout -> {"CircularEmbedding"},(*Ensures pentagon shape*)
  ImageSize -> 200], 
 Graphics[Text[Style["", 14, Bold], Scaled[{0.5, 0.9}]]]]
```

<img src="notebook-assets/output-12.png" width="200" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

```wolfram
Show[Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 1 <-> 3, 
   1 <-> 4,  2 <-> 4, 2 <-> 5},(*Pentagon edges*)
  VertexLabels -> Automatic, 
  EdgeLabels -> {1 <-> 2 -> "X", 2 <-> 3 -> "Y", 3 <-> 4 -> "Z", 
    4 <-> 5 -> "W", 5 <-> 1 -> "U", 1 <-> 3 -> "A", 1 <-> 4 -> "B", 
    2 <-> 4 -> "C", 2 <-> 5 -> "D"}, 
  GraphLayout -> {"CircularEmbedding"},(*Ensures pentagon shape*)
  ImageSize -> 200], 
 Graphics[Text[Style["", 14, Bold], Scaled[{0.5, 0.9}]]]]
```

<img src="notebook-assets/output-13.png" width="200" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

```wolfram
Show[Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 1 <-> 3, 
   1 <-> 4,  2 <-> 4, 2 <-> 5, 3 <-> 5},(*Pentagon edges*)
  VertexLabels -> Automatic, 
  EdgeLabels -> {1 <-> 2 -> "X", 2 <-> 3 -> "Y", 3 <-> 4 -> "Z", 
    4 <-> 5 -> "W", 5 <-> 1 -> "U", 1 <-> 3 -> "A", 1 <-> 4 -> "B", 
    2 <-> 4 -> "C", 2 <-> 5 -> "D", 3 <-> 5 -> "E"}, 
  GraphLayout -> {"CircularEmbedding"},(*Ensures pentagon shape*)
  ImageSize -> 200], 
 Graphics[Text[Style["", 14, Bold], Scaled[{0.5, 0.9}]]]]
```

<img src="notebook-assets/output-14.png" width="200" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

To understand vector fields on smooth manifolds, we aim to further examine a mesh, allowing us to approximate the continuous case. In the mesh, locally, we can see n-gon with an extra vertex in the middle with edges connect to each of the vertices of the n-gon like the following:

```wolfram
Show[Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 
   5 <-> 1,(*Pentagon edges*)1 <-> 6, 2 <-> 6, 3 <-> 6, 4 <-> 6, 
   5 <-> 6},(*Central vertex connections*)
  VertexCoordinates -> {{Cos[2 Pi/5], 
     Sin[2 Pi/5]},(*Vertex 1*){Cos[4 Pi/5], 
     Sin[4 Pi/5]},(*Vertex 2*){Cos[6 Pi/5], 
     Sin[6 Pi/5]},(*Vertex 3*){Cos[8 Pi/5], 
     Sin[8 Pi/5]},(*Vertex 4*){Cos[10 Pi/5], 
     Sin[10 Pi/5]},(*Vertex 5*){0, 0} (*Central vertex (6)*)}, 
  VertexLabels -> Placed[Automatic, Center], ImageSize -> 200], 
 Graphics[Text[Style["", 14, Bold], Scaled[{0.5, 0.95}]]]]
```

<img src="notebook-assets/output-15.png" width="200" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

This is similar to a (n+1)-gon with some vertices not connected by edges like the following:

```wolfram
Show[Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 1 <-> 6, 
   2 <-> 6, 3 <-> 6, 4 <-> 6, 5 <-> 6},(*Pentagon edges*)
  VertexLabels -> Automatic, 
  GraphLayout -> {"CircularEmbedding"},(*Ensures pentagon shape*)
  ImageSize -> 200], 
 Graphics[Text[Style["", 14, Bold], Scaled[{0.5, 0.9}]]]]
```

<img src="notebook-assets/output-16.png" width="200" alt="Wolfram Language output from Exploring Vector Fields and Derivations on a Grid">

</details>

<details>
<summary>Example of RandomGraphVectorField and SmoothGraphVectorField</summary>

### On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon

```wolfram
graph6v = 
  Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 1 <-> 6, 
    2 <-> 6, 3 <-> 6, 4 <-> 6, 5 <-> 6}, 
   VertexCoordinates -> {{Cos[2 Pi/5], 
      Sin[2 Pi/5]},(*Vertex 1*){Cos[4 Pi/5], 
      Sin[4 Pi/5]},(*Vertex 2*){Cos[6 Pi/5], 
      Sin[6 Pi/5]},(*Vertex 3*){Cos[8 Pi/5], 
      Sin[8 Pi/5]},(*Vertex 4*){Cos[10 Pi/5], 
      Sin[10 Pi/5]},(*Vertex 5*){0, 0} (*Central vertex*)}, 
   VertexSize -> 0.1, VertexLabels -> Automatic, ImageSize -> 200];

(*Generate a Random Vector Field*)
randomVectorField = RandomGraphVectorField[graph6v];

(*Smooth the Random Vector Field*)
smoothedVectorField = 
  SmoothGraphVectorField[graph6v, randomVectorField];

(*Visualize the Random Vector Field*)
GraphVectorFieldPlot[graph6v, randomVectorField]

(*Visualize the Smoothed Vector Field*)
GraphVectorFieldPlot[graph6v, smoothedVectorField]
```

<img src="notebook-assets/output-17.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

<img src="notebook-assets/output-18.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

```wolfram
(*Define the Graph*)
graph3 = 
  Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 1 <-> 6, 
    2 <-> 6, 3 <-> 6, 4 <-> 6, 
    5 <-> 6},(*Pentagon edges with central vertex connections*)
   VertexLabels -> Automatic, 
   GraphLayout -> {"CircularEmbedding"},(*Ensures pentagon shape*)
   ImageSize -> 200];

(*Generate a Random Vector Field*)
randomVectorField3 = RandomGraphVectorField[graph3];

(*Smooth the Random Vector Field*)
smoothedVectorField3 = 
  SmoothGraphVectorField[graph3, randomVectorField3];

(*Visualize the Random Vector Field*)
GraphVectorFieldPlot[graph3, randomVectorField3]

(*Visualize the Smoothed Vector Field*)
GraphVectorFieldPlot[graph3, smoothedVectorField3]
```

<img src="notebook-assets/output-19.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

<img src="notebook-assets/output-20.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

### On a Complete Graph with 5 Vertices

```wolfram
(*Define the Graph*)
graph2 = 
  Graph[{1 <-> 2, 2 <-> 3, 3 <-> 4, 4 <-> 5, 5 <-> 1, 1 <-> 3, 
    1 <-> 4, 2 <-> 4, 2 <-> 5, 3 <-> 5},(*Pentagon edges*)
   VertexLabels -> Automatic, 
   EdgeLabels -> {1 <-> 2 -> "X", 2 <-> 3 -> "Y", 3 <-> 4 -> "Z", 
     4 <-> 5 -> "W", 5 <-> 1 -> "U", 1 <-> 3 -> "A", 1 <-> 4 -> "B", 
     2 <-> 4 -> "C", 2 <-> 5 -> "D", 3 <-> 5 -> "E"}, 
   GraphLayout -> {"CircularEmbedding"}, 
   VertexSize -> 0.01, (*Ensures pentagon shape*)ImageSize -> 200];

(*Generate a Random Vector Field*)
randomVectorField2 = RandomGraphVectorField[graph2];

(*Smooth the Random Vector Field*)
smoothedVectorField2 = 
  SmoothGraphVectorField[graph2, randomVectorField2];

(*Visualize the Random Vector Field*)
GraphVectorFieldPlot[graph2, randomVectorField2]

(*Visualize the Smoothed Vector Field*)
GraphVectorFieldPlot[graph2, smoothedVectorField2]
```

<img src="notebook-assets/output-21.png" width="200" alt="Wolfram Language output from On a Complete Graph with 5 Vertices">

<img src="notebook-assets/output-22.png" width="200" alt="Wolfram Language output from On a Complete Graph with 5 Vertices">

<img src="notebook-assets/equation-23.png" width="750" alt="Mathematical expression from the notebook">

</details>

<details>
<summary>Computing Vector Fields and Derivations on a Discretized Mesh</summary>

### Generate Graph for a Discretized Mesh

```wolfram
graphMesh = IndexGraph[
   MeshConnectivityGraph[
    DiscretizeRegion[Rectangle[{0, 0}, {1, 1}], MaxCellMeasure -> .01],
    VertexSize -> {"Scaled", .015},
    VertexStyle -> Black,
    EdgeStyle -> Gray
    ]];

graphVertices = graphMesh // VertexCount // Range;
graphVertexCoordinates = graphMesh // GraphEmbedding;
graphEdges = graphMesh // EdgeList;
coordsLookup = 
  AssociationThread[graphVertices, graphVertexCoordinates];
graphEdgeWeights = 
  Subtract @@@ Map[coordsLookup, graphEdges, {2}] // Map[Norm];

graphMesh = 
 Graph[graphVertices, graphEdges, 
  VertexCoordinates -> graphVertexCoordinates, 
  EdgeWeight -> MapThread[Rule, {graphEdges, graphEdgeWeights}], 
  VertexSize -> 0.2`, EdgeStyle -> GrayLevel[0.8]]
```

<img src="notebook-assets/output-23.png" width="360" alt="A graph constructed from a discretized square">

### Plot Random Vector Field

This random graph does not closely mimic continuous space. For instance, multiple vector fields of neighboring vertices point directly opposite to one another, highlighting inconsistencies. As a result, we want to smooth it out to better mimic continuous space with our discrete graphs.

```wolfram
vectorField = RandomGraphVectorField[graphMesh];
GraphVectorFieldPlot[graphMesh, vectorField]
```

<img src="notebook-assets/output-24.png" width="360" alt="A random vector field on the discretized mesh">

### Smooth Vector Field on Graph

Compared to the vector field on the graph, we can see that after a few steps of smoothing, the vector field in the vertex in the center is comparatively much more aligned with the direction of the vector field associated to its neighboring vertices. We can see that it mimic the continuous space much better.

```wolfram
Do[vectorField = SmoothGraphVectorField[graphMesh, vectorField], {10}];
GraphVectorFieldPlot[graphMesh, vectorField]
```

<img src="notebook-assets/output-25.png" width="360" alt="The smoothed vector field on the discretized mesh">

Compared to the vector field on the graph, we can see that after a few steps of smoothing the vector field graph, the vector field in the vertex in the center is comparatively much more aligned with the direction of the vector field associated to its neighboring vertices. We can see that it mimic the continuous space much better.

### Derivations

#### On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon

```wolfram
f = RandomGraphFunction[graph6v];
Labeled[GraphFunctionPlot[graph6v, f], "scalar field f"]

g = RandomGraphFunction[graph6v];
Labeled[GraphFunctionPlot[graph6v, g], "scalar field g"]
```

<img src="notebook-assets/output-26.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

<img src="notebook-assets/output-27.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

```wolfram
randomVectorField6v = RandomGraphVectorField[graph6v];
smoothedVectorField6v = 
  SmoothGraphVectorField[graph6v, randomVectorField6v];
f = RandomGraphFunction[graph6v];
g = RandomGraphFunction[graph6v];
Labeled[Show[GraphVectorFieldPlot[graph6v, smoothedVectorField6v], 
  GraphFunctionPlot[graph6v, f]], "Scalar Field f"]
Labeled[Show[GraphVectorFieldPlot[graph6v, smoothedVectorField6v], 
  GraphFunctionPlot[graph6v, g]], "Scalar Field g"]
```

<img src="notebook-assets/output-28.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

<img src="notebook-assets/output-29.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

```wolfram
DF = graphDerivation[graph6v, smoothedVectorField6v, f];
DG = graphDerivation[graph6v, smoothedVectorField6v, g];
DFG = graphDerivation[graph6v, smoothedVectorField6v, f*g];

Labeled[Show[GraphFunctionPlot[graph6v, DF]], "Scalar Field Δf"]

Labeled[Show[GraphFunctionPlot[graph6v, DG]], "Scalar Field Δg"]

Labeled[Show[
  GraphFunctionPlot[graph6v, DFG]], "Scalar Field Δ(f · g)"]
```

<img src="notebook-assets/output-30.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

<img src="notebook-assets/output-31.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

<img src="notebook-assets/output-32.png" width="200" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

```wolfram
(f*DG + g*DF + DF*DG) == DFG
```

<img src="notebook-assets/output-33.png" width="31" alt="Wolfram Language output from On a Pentagon with a vertex in the middle connecting with all vertices on the pentagon">

#### On a Mesh

```wolfram
f = RandomGraphFunction[graphMesh];
Labeled[GraphFunctionPlot[graphMesh, f], "scalar field f"]

g = RandomGraphFunction[graphMesh];
Labeled[GraphFunctionPlot[graphMesh, g], "scalar field g"]
```

<img src="notebook-assets/output-34.png" width="360" alt="Wolfram Language output from On a Mesh">

<img src="notebook-assets/output-35.png" width="360" alt="Wolfram Language output from On a Mesh">

<img src="notebook-assets/input-02.png" width="970" alt="Wolfram Language input from On a Mesh">

<img src="notebook-assets/output-36.png" width="360" alt="Wolfram Language output from On a Mesh">

<img src="notebook-assets/input-03.png" width="405" alt="Wolfram Language input from On a Mesh">

<img src="notebook-assets/output-37.png" width="360" alt="Wolfram Language output from On a Mesh">

<img src="notebook-assets/output-38.png" width="360" alt="Wolfram Language output from On a Mesh">

<img src="notebook-assets/output-39.png" width="360" alt="Wolfram Language output from On a Mesh">

We can see that the discrete <img src="notebook-assets/equation-24.png" width="198" alt="Mathematical expression from the notebook"> (up to numerical precision).

```wolfram
(f*DG + g*DF + DF*DG) - DFG // MinMax
```

<img src="notebook-assets/output-40.png" width="236" alt="Wolfram Language output from On a Mesh">

</details>

<details>
<summary>Acknowledgment</summary>

I am profoundly thankful to Dugan Hammock and Utkarsh Bajaj for setting up the topics and examples, guiding me through the project, and patiently answering my questions. I am also deeply grateful to Xerxes Arsiwalla for providing valuable suggestions to prepare for the winter school, recommending directions for the topics, and helping improve the project. I deeply appreciate Stephen Wolfram and all the speakers for their inspiring talks and discussions during the winter school. Finally, I am immensely grateful to the winter school staff for their efforts in making this an incredible opportunity for learning and exploration!

</details>

<details>
<summary>CITE THIS NOTEBOOK</summary>

<a href="https://community.wolfram.com/groups/-/m/t/3358302">Exploring vector fields on graphs and their derivations</a> by <a href="https://community.wolfram.com/web/michellejingdong">Michelle Jing Dong</a><br>Wolfram Community, STAFF PICKS, January 16, 2025 <a href="https://community.wolfram.com/groups/-/m/t/3358302">https://community.wolfram.com/groups/-/m/t/3358302</a>

</details>
