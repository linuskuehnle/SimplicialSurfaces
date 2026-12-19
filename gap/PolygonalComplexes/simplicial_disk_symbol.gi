BindGlobal( "__SIMPLICIAL_DiskSymbol_BoundaryWalk",
function(disk, firstVertex, firstEdge)
    local boundaryVertexPath, boundaryEdgePath, boundaryFacePath,
          faceByBoundaryEdge,
          newfirstVertex, newFirstEdge, boundaryVertex, boundaryEdge,
          boundaryFace, innerFace, edge, foundNewEdge;

    boundaryVertexPath    := [];
    boundaryEdgePath      := [];
    boundaryFacePath      := [];
    faceByBoundaryEdge    := [];

    if Length(Faces(disk)) = 0 then
        return [ boundaryVertexPath, boundaryEdgePath, boundaryFacePath,
                 faceByBoundaryEdge ];
    fi;

    # Create a cyclic vertex path from firstVertex in direction of firstEdge
    boundaryVertex := firstVertex;
    boundaryEdge   := firstEdge;
    repeat
        Add(boundaryVertexPath   , boundaryVertex);
        Add(boundaryEdgePath     , boundaryEdge);

        Add(boundaryFacePath     , FacesOfEdge(disk, boundaryEdge)[1]);

        if VerticesOfEdge(disk, boundaryEdge)[1] = boundaryVertex then
            boundaryVertex := VerticesOfEdge(disk, boundaryEdge)[2];
        else
            boundaryVertex := VerticesOfEdge(disk, boundaryEdge)[1];
        fi;

        # Find new boundary edge by checking the edges of vertex incidence
        # for the new boundary vertex
        foundNewEdge := false;
        for edge in EdgesOfVertex(disk, boundaryVertex) do
            if edge <> boundaryEdge and IsBoundaryEdge(disk, edge) then
                boundaryEdge := edge;
                foundNewEdge := true;
                break;
            fi;
        od;

        # Catch the case where the while loop would not terminate for a given
        # value of arg disk
        if not foundNewEdge then
            Error("boundary face walk failed: given complex is not a disk\n");
        fi;
    until boundaryVertex = firstVertex;

    # Collect the face of each boundary edge
    for edge in BoundaryEdges(disk) do
        # faces of edge incidence of a boundary edge has exactly one face
        boundaryFace := FacesOfEdge(disk, edge)[1];

        Add(faceByBoundaryEdge, boundaryFace, edge);
    od;

    return [ boundaryVertexPath, boundaryEdgePath, boundaryFacePath,
             faceByBoundaryEdge ];
end);

BindGlobal( "__SIMPLICIAL_DiskSymbol_BuildCore",
function(disk, boundaryVertexPath)
    local isBoundaryVertex, peeledVerticesOfEdges, peeledEdgesOfFaces,
          isEdgeOfBoundaryVertex, v, e, f, vertices, edges, newDisk;

    isBoundaryVertex := [];
    for v in Vertices(disk) do
        Add(isBoundaryVertex, v in boundaryVertexPath, v);
    od;

    peeledVerticesOfEdges  := [];
    isEdgeOfBoundaryVertex := [];
    for e in [1..Length(VerticesOfEdges(disk))] do
        if not IsBound(VerticesOfEdges(disk)[e]) then
            continue;
        fi;
        vertices := VerticesOfEdge(disk, e);

        if not ForAny(vertices, v -> isBoundaryVertex[v]) then
            Add(peeledVerticesOfEdges, vertices, e);
            Add(isEdgeOfBoundaryVertex, false, e);
        else
            Add(isEdgeOfBoundaryVertex, true, e);
        fi;
    od;

    peeledEdgesOfFaces := [];
    for f in [1..Length(EdgesOfFaces(disk))] do
        if not IsBound(EdgesOfFaces(disk)[f]) then
            continue;
        fi;
        edges := EdgesOfFace(disk, f);

        if not ForAny(edges, e -> isEdgeOfBoundaryVertex[e]) then
            Add(peeledEdgesOfFaces, edges, f);
        fi;
    od;

    return SimplicialComplexByDownwardIncidence(
        Difference(Vertices(disk), Union(boundaryVertexPath, Flat(peeledVerticesOfEdges))),
        peeledVerticesOfEdges, peeledEdgesOfFaces);
end);

BindGlobal( "__SIMPLICIAL_DiskSymbol_FindSubcomponents",
function(disk)
    local subdisks, subdisk, trees, tree, separator, vertexComponentLinks,
          v, e, vertexHasIsolatedEdge, vertexSCCs,
          treeVerticesOfEdges, treeComplex,
          looseVerticesByTree, looseVertices, i;

    # Split into subdisks by computing the strongly connected components.
    subdisks := StronglyConnectedComponents(disk);

    # If disk consists of just one SCC and that SCC equals disk, return early.
    if Length(subdisks) = 1 and subdisks[1] = disk then
        return [[disk], [], [], []];
    fi;

    # Find all vertices of a subdisk that match one of the two cases:
    # - incidence to at least two different subdisks
    # - incidence to one subdisk and at least one isolated edge
    #
    vertexHasIsolatedEdge := [];
    for v in Vertices(disk) do
        Add(vertexHasIsolatedEdge, false, v);
    od;

    for e in IsolatedEdges(disk) do
        for v in VerticesOfEdge(disk, e) do
            vertexHasIsolatedEdge[v] := true;
        od;
    od;
    #
    vertexSCCs := [];
    for v in Vertices(disk) do
        Add(vertexSCCs, [], v);

        for i in [1..Length(subdisks)] do
            subdisk := subdisks[i];

            if v in Vertices(subdisk) then
                Add(vertexSCCs[v], i);
            fi;
        od;
    od;
    #
    vertexComponentLinks := [];
    for v in Vertices(disk) do
        vertexComponentLinks[v] := [];
        if Length(vertexSCCs[v]) >= 2 or vertexHasIsolatedEdge[v] then
            vertexComponentLinks[v] := ShallowCopy(vertexSCCs[v]);
        fi;
    od;

    # Derive trees
    #
    treeVerticesOfEdges := [];
    # An edge between two separators can still belong to a subdisk.
    for e in IsolatedEdges(disk) do
        treeVerticesOfEdges[e] := VerticesOfEdge(disk, e);
    od;
    #
    treeComplex := SimplicialComplexByDownwardIncidence( treeVerticesOfEdges, [] );
    trees       := ConnectedComponents(treeComplex);

    # Compute the remaining component links which are the ones containing a tree.
    for i in [1..Length(trees)] do
        tree := trees[i];

        for separator in [1..Length(vertexComponentLinks)] do
            if not IsBound(vertexComponentLinks[separator]) or
               Length(vertexComponentLinks[separator]) = 0 then
                continue;
            fi;

            for v in Vertices(tree) do
                if v = separator then
                    Add(vertexComponentLinks[separator], Length(subdisks) + i);
                    break;
                fi;
            od;
        od;
    od;

    # Find tree vertices that are loose which are vertices that have
    # only one incident edge and are not a separator.
    looseVerticesByTree := [];
    for tree in trees do
        looseVertices := Filtered( Vertices(tree),
                                   v -> Length(EdgesOfVertex(tree, v) ) = 1 and
                                        Length(vertexComponentLinks[v]) = 0 );

        Add(looseVerticesByTree, looseVertices);
    od;

    return [subdisks, trees, vertexComponentLinks, looseVerticesByTree];
end);


BindGlobal( "__SIMPLICIAL_DiskSymbol_HookLooseVertices",
function(disk, looseVertices, boundaryVertexPath)
    local v, hookVertices, hookVerticesByLooseVertex;

    hookVerticesByLooseVertex := [];
    for v in looseVertices do
        hookVertices := Filtered( NeighbourVerticesOfVertex(disk, v),
                                  n -> n in boundaryVertexPath );

        Add(hookVerticesByLooseVertex, hookVertices, v);
    od;

    return hookVerticesByLooseVertex;
end);


BindGlobal( "__SIMPLICIAL_DiskSymbol_ComputeCoreCycle",
function(disk, core, firstVertex, firstEdge, f)
    local coreCycle, counts, count, v, e;

    # The hook fixes which side of a tree edge we start on.
    coreCycle := [];
    counts := [];
    v := firstVertex;
    e := firstEdge;
    repeat
        Add(coreCycle, v);
        v := OtherVertexOfEdge(disk, v, e);

        # Sweep only the exterior sector between these two core edges.
        # A later visit to v can have a different sector.
        count := 0;
        repeat
            if ForAny(EdgesOfFace(disk, f), edge -> IsBoundaryEdge(disk, edge)) then
                count := count + 1;
            fi;
            e := OtherEdgeOfVertexInFace(disk, v, e, f);
            if not e in Edges(core) then
                # Step to the next face
                f := NeighbourFaceByEdge(disk, f, e);
            fi;
        until e in Edges(core);
        Add(counts, count);
    until v = firstVertex and e = firstEdge;

    # Each sweep counts the arrival vertex. The last arrival closes the walk.
    Add(counts, Remove(counts), 1);
    return rec(cycle := coreCycle, counts := counts);
end);

BindGlobal( "__SIMPLICIAL_DiskSymbol_HookLayer",
function(disk, core, boundaryVertexPath, boundaryEdgePath)
    local hooks, visited, i, hookVertex, e, f, firstVertex, firstEdge, hook;

    # The first eligible boundary vertex wins for each component. A chord
    # can expose several components in the same fan, so finish the fan.
    hooks := [];
    visited := [];
    # A vertex such as an ear may have no incident triangle with a core edge.
    e := Last(boundaryEdgePath);
    for i in [1..Length(boundaryVertexPath)] do
        hookVertex := boundaryVertexPath[i];
        f := FacesOfEdge(disk, e)[1];
        while e <> boundaryEdgePath[i] do
            # Sweep from the incoming to the outgoing boundary edge.
            # Starting the opposite edge at the endpoint on the incoming
            # spoke gives the core walk the same orientation as the boundary.
            firstVertex := OtherVertexOfEdge(disk, hookVertex, e);
            firstEdge := OtherEdgeOfVertexInFace(disk, firstVertex, e, f);
            if firstEdge in Edges(core) and not firstVertex in visited then
                hook := __SIMPLICIAL_DiskSymbol_ComputeCoreCycle(
                    disk, core, firstVertex, firstEdge, f);
                hook.vertex := hookVertex;
                hook.edge := firstEdge;
                Add(hooks, hook);
                UniteSet(visited, Set(hook.cycle));
            fi;
            e := OtherEdgeOfVertexInFace(disk, hookVertex, e, f);
            if e <> boundaryEdgePath[i] then
                f := NeighbourFaceByEdge(disk, f, e);
            fi;
        od;
    od;
    return hooks;
end);

BindGlobal( "__SIMPLICIAL_DiskSymbol_BuildSymbol",
function(disk, firstVertex, firstEdge)
    local allSubdisks, boundaryVertexPathOfDisk, lines,
          pathDataOfDisk, layerConnects, componentLinksOfDisk,
          hookVertsByLooseVertOfDisk, diskQueue, queueElem,
          boundaryWalkRes, findSubcompsRes, boundaryVertexPath, boundaryEdgePath,
          boundaryFacePath, faceByBoundaryEdge, newfirstVertex,
          newFirstEdge,
          coreComplex, subdisks, subdisk, trees, tree, newComponentLinks, looseVerticesByTree,
          looseVerts, hookVertsByLooseVert, diskComponentLinks, hook,
          coreCycle, i, nextVertex, children, faceDegrees, formatCoreWalk, v;
        
    allSubdisks := [];

    boundaryVertexPathOfDisk    := [];
    lines := [];
    formatCoreWalk := function(cycle, counts)
        return Concatenation("(", JoinStringsWithSeparator(List(counts, String), ","),
                             ") core=", String([cycle]));
    end;

    layerConnects   := [];
    componentLinksOfDisk  := [[]]; # first disk does not have any subcomponents.
    #
    hookVertsByLooseVertOfDisk := [];

    diskQueue := [[disk, firstVertex, firstEdge]];

    while Length(diskQueue) > 0 do
        queueElem := Remove(diskQueue);
        #
        disk        := queueElem[1];
        firstVertex := queueElem[2];
        firstEdge   := queueElem[3];

        Add(allSubdisks, disk);

        boundaryWalkRes := __SIMPLICIAL_DiskSymbol_BoundaryWalk(disk, firstVertex, firstEdge);
        #
        boundaryVertexPath    := boundaryWalkRes[1];
        boundaryEdgePath      := boundaryWalkRes[2];
        boundaryFacePath      := boundaryWalkRes[3];
        faceByBoundaryEdge    := boundaryWalkRes[4];
        #
        Add(boundaryVertexPathOfDisk   , boundaryVertexPath);

        # Record the current disk before the core walk selects child starts.
        faceDegrees := List(boundaryVertexPath, v -> FaceDegreeOfVertex(disk, v));
        Add(lines, Concatenation("firstVertex=", String(firstVertex),
                                 " firstEdge=", String(firstEdge),
                                 " faceDegrees=(", JoinStringsWithSeparator(
                                     List(faceDegrees, String), ","), ")"));

        coreComplex := __SIMPLICIAL_DiskSymbol_BuildCore(disk, boundaryVertexPath);
        if IsEmpty(Vertices(coreComplex)) then
            Add(lines, "core empty");
            continue;
        fi;
        # An isolated vertex has one exterior sector covering its whole fan.
        for v in IsolatedVertices(coreComplex) do
            Add(lines, formatCoreWalk([v],
                [Length(Intersection(FacesOfVertex(disk, v), boundaryFacePath))]));
        od;
        if IsEmpty(Edges(coreComplex)) then
            continue;
        fi;
        #
        findSubcompsRes := __SIMPLICIAL_DiskSymbol_FindSubcomponents(coreComplex);
        #
        subdisks            := ShallowCopy(findSubcompsRes[1]);
        trees               := findSubcompsRes[2];
        newComponentLinks   := findSubcompsRes[3]; # vertices
        looseVerticesByTree := findSubcompsRes[4];
        #
        if ForAny(subdisks, subdisk -> EulerCharacteristic(subdisk) <> 1) then
            Error("euler characteristic of a subdisk does not equal 1\n");
        fi;
        #
        Add(componentLinksOfDisk, newComponentLinks);
        #
        # Boundary chords can split the core into several components.
        children := [];
        for hook in __SIMPLICIAL_DiskSymbol_HookLayer(
                disk, coreComplex, boundaryVertexPath, boundaryEdgePath) do
            coreCycle := hook.cycle;
            Add(layerConnects, [hook.vertex, coreCycle[1], hook.edge]);
            Add(lines, formatCoreWalk(coreCycle, hook.counts));

            # The first directed boundary edge identifies both the child and
            # its starting direction, even when children share a vertex.
            for i in [1..Length(coreCycle)] do
                firstVertex := coreCycle[i];
                nextVertex := coreCycle[1 + i mod Length(coreCycle)];
                firstEdge := Intersection(EdgesOfVertex(coreComplex, firstVertex),
                                          EdgesOfVertex(coreComplex, nextVertex))[1];
                subdisk := First(subdisks, s -> firstEdge in Edges(s));
                if subdisk <> fail then
                    Add(children, [subdisk, firstVertex, firstEdge]);
                    Remove(subdisks, Position(subdisks, subdisk));
                fi;
            od;
        od;
        if not IsEmpty(subdisks) then
            Error("core walk missed a subdisk");
        fi;
        # Remove takes the last entry, so push children in reverse walk order.
        Append(diskQueue, Reversed(children));

        looseVerts := Union(looseVerticesByTree);
        #
        hookVertsByLooseVert := __SIMPLICIAL_DiskSymbol_HookLooseVertices(
                                    disk,
                                    looseVerts,
                                    boundaryVertexPath
                                );
        #
        if ForAny(hookVertsByLooseVert, hookVerts -> Length(hookVerts) = 0) then
            Error("a loose vertex has no boundary neighbour vertices\n");
        fi;
        #
        Add(hookVertsByLooseVertOfDisk, hookVertsByLooseVert);
    od;

    return JoinStringsWithSeparator(lines, "\n");
end);


InstallMethod( DiskSymbolOfSimplicialComplex,
"for a simplicial complex and two positive integers",
[IsPolygonalComplex, IsPosInt, IsPosInt],
function(complex, firstVertex, firstEdge)
    # Check if complex is a simplicial disk
    if   not IsSimplicialSurface(complex) then
        Error("DiskSymbolOfSimplicialComplex: complex must be a simplicial surface\n");
    elif EulerCharacteristic(complex) <> 1 then
        Error("DiskSymbolOfSimplicialComplex: euler characteristic of complex must be equal to 1\n");
    elif IsClosedComplex(complex)      then
        Error("DiskSymbolOfSimplicialComplex: complex must have a boundary\n");
    elif not IsConnectedComplex(complex)   then
        Error("DiskSymbolOfSimplicialComplex: complex must be connected\n");
    fi;

    if   not IsBoundaryVertex(complex, firstVertex) then
        Error(Concatenation("DiskSymbolOfSimplicialComplex: given value for argument ",
                            "firstVertex must be a boundary vertex of given complex\n"));
    elif not IsBoundaryEdge  (complex, firstEdge  ) then
        Error(Concatenation("DiskSymbolOfSimplicialComplex: given value for argument ",
                            "firstEdge must be a boundary edge of given complex\n"));
    elif not firstVertex in VerticesOfEdge(complex, firstEdge) then
        Error("DiskSymbolOfSimplicialComplex: firstEdge must contain firstVertex\n");
    fi;

    return DiskSymbolOfSimplicialComplexNC(complex, firstVertex, firstEdge);
end);


InstallMethod( DiskSymbolOfSimplicialComplexNC,
"for a simplicial complex and two positive integers",
[IsPolygonalComplex, IsPosInt, IsPosInt],
function(complex, firstVertex, firstEdge)
    local complexCpy;

    complexCpy := ShallowCopy(complex);

    return __SIMPLICIAL_DiskSymbol_BuildSymbol(complexCpy, firstVertex, firstEdge);
end);
