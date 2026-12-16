gap> START_TEST("diskSymbol.tst");

# Two subdisks joined by a bridge with a pendant edge at 16.
gap> disk := SimplicialSurfaceByVerticesInFaces([
> [1,2,13],[2,13,14],[2,3,14],[3,14,16],[3,16,17],[3,4,17],
> [4,5,17],[5,17,16],[5,16,18],[5,6,18],[6,18,19],[6,7,19],
> [7,8,19],[8,19,20],[8,9,20],[9,20,18],[9,10,18],[10,18,16],
> [10,11,16],[11,16,15],[11,12,15],[12,15,13],[12,1,13],
> [13,14,15],[14,15,16],[18,19,20]]);;
gap> edgeBetween := function(d,v,w) return Intersection(EdgesOfVertex(d,v),EdgesOfVertex(d,w))[1]; end;;
gap> diskHookStarts := function(d,v,w)
>     local path, core, hooks;
>     path := __SIMPLICIAL_DiskSymbol_BoundaryWalk(d,v,edgeBetween(d,v,w));
>     core := __SIMPLICIAL_DiskSymbol_BuildCore(d,path[1]);
>     hooks := __SIMPLICIAL_DiskSymbol_HookLayer(d,core,path[1],path[2]);
>     return List(hooks,h -> [h.vertex,h.cycle[1],h.cycle[2]]);
> end;;

# Vertex 1 has no opposite core edge. The first eligible fan depends on direction.
gap> diskHookStarts(disk,1,2);
[ [ 2, 13, 14 ] ]
gap> diskHookStarts(disk,1,12);
[ [ 12, 13, 15 ] ]

# At 3 the fan contains two core edges. Reverse the sweep as well.
gap> diskHookStarts(disk,3,4);
[ [ 3, 14, 16 ] ]
gap> diskHookStarts(disk,3,2);
[ [ 3, 17, 16 ] ]
gap> symbol := DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2));;
gap> Print(ReplacedString(symbol," core=", "\ncore="),"\n");
firstVertex=1 firstEdge=1 faceDegrees=(2,3,4,2,4,3,2,3,3,3,3,3)
(2,1,0,2,0,1,2,1,1,1,1)
core=[ [ 13, 14, 16, 17, 16, 18, 19, 20, 18, 16, 15 ] ]
firstVertex=13 firstEdge=36 faceDegrees=(1,2,1,2)
core empty
firstVertex=18 firstEdge=43 faceDegrees=(1,1,1)
core empty
gap> symbol := DiskSymbolOfSimplicialComplex(disk,8,edgeBetween(disk,8,7));;
gap> Print(ReplacedString(symbol," core=", "\ncore="),"\n");
firstVertex=8 firstEdge=20 faceDegrees=(3,2,3,4,2,4,3,2,3,3,3,3)
(1,2,1,0,2,0,1,2,1,1,1)
core=[ [ 20, 19, 18, 16, 17, 16, 14, 13, 15, 16, 18 ] ]
firstVertex=20 firstEdge=45 faceDegrees=(1,1,1)
core empty
firstVertex=16 firstEdge=39 faceDegrees=(1,2,1,2)
core empty

# The three visits to vertex 16 cover different exterior sectors.
gap> path := __SIMPLICIAL_DiskSymbol_BoundaryWalk(disk,1,edgeBetween(disk,1,2));;
gap> core := __SIMPLICIAL_DiskSymbol_BuildCore(disk,path[1]);;
gap> hook := __SIMPLICIAL_DiskSymbol_HookLayer(disk,core,path[1],path[2])[1];;
gap> hook.counts{Positions(hook.cycle,16)};
[ 0, 0, 1 ]

# An outer boundary alone contributes no cyclet.
gap> disk := SimplicialSurfaceByVerticesInFaces([[1,2,3]]);;
gap> Print(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2)),"\n");
firstVertex=1 firstEdge=1 faceDegrees=(1,1,1)
core empty

# A singleton core has one sector covering all three boundary faces.
gap> disk := SimplicialSurfaceByVerticesInFaces([[1,2,4],[2,3,4],[3,1,4]]);;
gap> Print(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2)),"\n");
firstVertex=1 firstEdge=1 faceDegrees=(2,2,2)
(3) core=[ [ 4 ] ]

# Three layers, each with a single subdisk until the terminal triangle.
gap> ring := i -> List([[1,2,4],[2,4,5],[2,3,5],[3,5,6],[3,1,6],[1,6,4]],f->f+i);;
gap> disk := SimplicialSurfaceByVerticesInFaces(Concatenation(ring(0),ring(3),[[7,8,9]]));;
gap> Print(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2)),"\n");
firstVertex=1 firstEdge=1 faceDegrees=(3,3,3)
(1,1,1) core=[ [ 6, 4, 5 ] ]
firstVertex=6 firstEdge=11 faceDegrees=(3,3,3)
(1,1,1) core=[ [ 8, 9, 7 ] ]
firstVertex=8 firstEdge=21 faceDegrees=(1,1,1)
core empty

# A boundary chord separates two triangular cores.
gap> disk := SimplicialSurfaceByVerticesInFaces(Concatenation(ring(0),
> [[4,5,6],[7,1,8],[1,8,9],[1,3,9],[3,9,10],[3,7,10],[7,10,8],[8,9,10]]));;

# Both components are first reached at 1, in opposite order on reversal.
gap> diskHookStarts(disk,1,2);
[ [ 1, 8, 9 ], [ 1, 6, 4 ] ]
gap> diskHookStarts(disk,1,7);
[ [ 1, 4, 6 ], [ 1, 9, 8 ] ]
gap> Print(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2)),"\n");
firstVertex=1 firstEdge=1 faceDegrees=(6,3,6,3)
(1,0,1) core=[ [ 8, 9, 10 ] ]
(0,1,1) core=[ [ 6, 4, 5 ] ]
firstVertex=8 firstEdge=21 faceDegrees=(1,1,1)
core empty
firstVertex=6 firstEdge=17 faceDegrees=(1,1,1)
core empty

# Removing [1,8,9] gives a five-vertex core walk, then a single edge.
gap> sphere := SimplicialSurfaceByVerticesInFaces([
> [1,7,9],[1,7,10],[1,8,9],[1,8,10],[2,3,5],[2,3,6],[2,4,5],[2,4,6],
> [3,5,7],[3,6,7],[4,5,8],[4,6,8],[5,7,9],[5,8,9],[6,7,10],[6,8,10]]);;
gap> disk := RemoveFace(sphere,3);;
gap> List([1,8,9],v -> Length(FacesOfVertex(disk,v)));
[ 3, 5, 3 ]
gap> Print(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,8)),"\n");
firstVertex=1 firstEdge=2 faceDegrees=(3,5,3)
(1,1,0,0,1) core=[ [ 7, 10, 6, 4, 5 ] ]
firstVertex=7 firstEdge=22 faceDegrees=(3,1,4,2,3)
(1,2) core=[ [ 3, 2 ] ]
gap> STOP_TEST("diskSymbol.tst", 1);
