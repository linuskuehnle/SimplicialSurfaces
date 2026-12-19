#! @BeginGroup SimplicialDiskSymbol
#! @Description
#! Each disk starts with a line giving its first vertex, first edge and
#! face degrees in boundary walk order, measured in that disk. The initial
#! walk starts at <A>startVertex</A> along <A>firstEdge</A>.
#! The header is followed by one cyclet per core walk. A disk with an
#! empty core has <C>core empty</C> on the line after its header.
#! Each entry counts faces in the exterior sector at that visit to the
#! core vertex that contain a boundary edge of the disk being peeled.
#! Repeated visits to a vertex count separate sectors. Subdisks follow
#! depth first, in order of their first directed edge on the core walk.
#! Each core component with edges starts at the first boundary vertex
#! incident to a triangle opposite a core edge. Sweeping its triangles
#! from the incoming to the outgoing boundary edge selects the first
#! such edge and orients the core walk in the boundary direction.
#! Each cyclet line also lists its core walk
#! using the original vertex labels. An isolated vertex gives a singleton
#! and a tree edge is traversed in both directions.
#! @Returns a string
#! @Arguments simplicial complex, startVertex, firstEdge
DeclareOperation( "DiskSymbolOfSimplicialComplex", [IsPolygonalComplex, IsPosInt, IsPosInt] );
#! @Arguments simplicial complex, startVertex, firstEdge
DeclareOperation( "DiskSymbolOfSimplicialComplexNC", [IsPolygonalComplex, IsPosInt, IsPosInt] );
#! @EndGroup
