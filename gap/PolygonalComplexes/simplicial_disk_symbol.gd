#! @BeginGroup SimplicialDiskSymbol
#! @Description
#! Returns one cyclet per line, starting at <A>startVertex</A> along
#! <A>firstEdge</A>. Each entry is four minus the number of incident
#! faces in the current disk. Subdisks follow depth first, in order of
#! their first directed edge on the core walk.
#! Each core component with edges starts at the first boundary vertex
#! incident to a triangle opposite a core edge. Sweeping its triangles
#! from the incoming to the outgoing boundary edge selects the first
#! such edge and orients the core walk in the boundary direction.
#! With <C>: coreCycles := true</C>, each line also lists the core walks
#! using the original vertex labels. An isolated vertex gives a singleton
#! and a tree edge is traversed in both directions.
#! @Returns a string
#! @Arguments simplicial complex, startVertex, firstEdge
DeclareOperation( "DiskSymbolOfSimplicialComplex", [IsPolygonalComplex, IsPosInt, IsPosInt] );
#! @Arguments simplicial complex, startVertex, firstEdge
DeclareOperation( "DiskSymbolOfSimplicialComplexNC", [IsPolygonalComplex, IsPosInt, IsPosInt] );
#! @EndGroup
