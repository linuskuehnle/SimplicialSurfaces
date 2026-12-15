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
gap> Print(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2)),"\n");
(2,1,0,2,0,1,2,1,1,1,1,1)
(3,2,3,2)
(3,3,3)
gap> Print(DiskSymbolOfSimplicialComplex(disk,8,edgeBetween(disk,8,7)),"\n");
(1,2,1,0,2,0,1,2,1,1,1,1)
(3,3,3)
(3,2,3,2)
gap> PositionSublist(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2):coreCycles),
>     "core=[ [ 13, 14, 16, 17, 16, 18, 19, 20, 18, 16, 15 ] ]") <> fail;
true

# A singleton core has no child walk.
gap> disk := SimplicialSurfaceByVerticesInFaces([[1,2,4],[2,3,4],[3,1,4]]);;
gap> DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2):coreCycles);
"(2,2,2) core=[ [ 4 ] ]"

# Three layers, each with a single subdisk until the terminal triangle.
gap> ring := i -> List([[1,2,4],[2,4,5],[2,3,5],[3,5,6],[3,1,6],[1,6,4]],f->f+i);;
gap> disk := SimplicialSurfaceByVerticesInFaces(Concatenation(ring(0),ring(3),[[7,8,9]]));;
gap> Print(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2):coreCycles),"\n");
(1,1,1) core=[ [ 6, 4, 5 ] ]
(1,1,1) core=[ [ 8, 9, 7 ] ]
(3,3,3) core=[  ]

# A boundary chord separates two triangular cores.
gap> disk := SimplicialSurfaceByVerticesInFaces(Concatenation(ring(0),
> [[4,5,6],[7,1,8],[1,8,9],[1,3,9],[3,9,10],[3,7,10],[7,10,8],[8,9,10]]));;
# Both components are first reached at 1, in opposite order on reversal.
gap> diskHookStarts(disk,1,2);
[ [ 1, 8, 9 ], [ 1, 6, 4 ] ]
gap> diskHookStarts(disk,1,7);
[ [ 1, 4, 6 ], [ 1, 9, 8 ] ]
gap> Print(DiskSymbolOfSimplicialComplex(disk,1,edgeBetween(disk,1,2):coreCycles),"\n");
(-2,1,-2,1) core=[ [ 8, 9, 10 ], [ 6, 4, 5 ] ]
(3,3,3) core=[  ]
(3,3,3) core=[  ]
gap> STOP_TEST("diskSymbol.tst", 1);
