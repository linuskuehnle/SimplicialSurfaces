#! @BeginGroup SimplicialDiskSymbol
#! @Description
#! Returns one cyclet per core walk, one per line. The outer boundary
#! starts at <A>startVertex</A> along <A>firstEdge</A> and sets the direction
#! without contributing a cyclet. An empty core gives an empty string.
#! Each entry counts faces in the exterior sector at that visit to the
#! core vertex that contain a boundary edge of the disk being peeled.
#! Repeated visits to a vertex count separate sectors. Subdisks follow
#! depth first, in order of their first directed edge on the core walk.
#! Each core component with edges starts at the first boundary vertex
#! incident to a triangle opposite a core edge. Sweeping its triangles
#! from the incoming to the outgoing boundary edge selects the first
#! such edge and orients the core walk in the boundary direction.
#! With <C>: coreCycles := true</C>, each line also lists its core walk
#! using the original vertex labels. An isolated vertex gives a singleton
#! and a tree edge is traversed in both directions.
#! @Returns a string
#! @Arguments simplicial complex, startVertex, firstEdge
DeclareOperation( "DiskSymbolOfSimplicialComplex", [IsPolygonalComplex, IsPosInt, IsPosInt] );
#! @Arguments simplicial complex, startVertex, firstEdge
DeclareOperation( "DiskSymbolOfSimplicialComplexNC", [IsPolygonalComplex, IsPosInt, IsPosInt] );
#! @EndGroup
