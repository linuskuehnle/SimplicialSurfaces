BindGlobal( "__SIMPLICIAL_DiskSymbol_BoundaryWalk",
function(disk, firstVertex, firstEdge)
    local boundaryVertexPath, boundaryEdgePath, boundaryFacePath,
          boundaryVertexDegrees, faceByBoundaryEdge,
          newfirstVertex, newFirstEdge, boundaryVertex, boundaryEdge,
          boundaryFace, innerFace, edge, foundNewEdge;

    boundaryVertexPath    := [];
    boundaryEdgePath      := [];
    boundaryFacePath      := [];
    boundaryVertexDegrees := [];
    faceByBoundaryEdge    := [];

    if Length(Faces(disk)) = 0 then
        return [ boundaryVertexPath, boundaryEdgePath,
                 boundaryVertexDegrees, faceByBoundaryEdge ];
    fi;

    # Create a cyclic vertex path from firstVertex in direction of firstEdge
    boundaryVertex := firstVertex;
    boundaryEdge   := firstEdge;
    repeat
        Add(boundaryVertexPath   , boundaryVertex);
        Add(boundaryEdgePath     , boundaryEdge);

        Add(boundaryFacePath     , FacesOfEdge(disk, boundaryEdge)[1]);

        Add(boundaryVertexDegrees, Length(FacesOfEdge(disk, boundaryEdge)));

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
             boundaryVertexDegrees, faceByBoundaryEdge ];
end);

BindGlobal( "__SIMPLICIAL_DiskSymbol_HookLayer",
function(disk, subdisk, boundaryVertexPath, boundaryEdgePath)
    local hookVertex, hookFirstEdge, firstVertex, firstEdge, v, n, e, boundaryFace, innerFace;

    hookVertex    := boundaryVertexPath[1];
    hookFirstEdge := boundaryEdgePath[1];

    # We need the face incident to the edge connecting the start vertex
    # and the last vertex relative to the vertex path.
    boundaryFace := FacesOfEdge(disk, boundaryEdgePath[Length(boundaryEdgePath)])[1];
    for e in EdgesOfFace(disk, boundaryFace) do
        if IsBoundaryEdge(disk, e) then
            continue;
        fi;

        if   VerticesOfEdge(disk, e)[1] = hookVertex then
            firstVertex := VerticesOfEdge(disk, e)[2];
        elif VerticesOfEdge(disk, e)[2] = hookVertex then
            firstVertex := VerticesOfEdge(disk, e)[1];
        else
            continue;
        fi;

        innerFace := Filtered( FacesOfEdge(disk, e), f -> f <> boundaryFace )[1];

        firstEdge := Filtered( EdgesOfFace(disk, innerFace),
                                    faceEdge -> faceEdge <> e and
                                        faceEdge in EdgesOfVertex(disk, firstVertex) )[1];
        break;
    od;

    return [hookVertex, firstVertex, firstEdge];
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

    return SimplicialComplexByDownwardIncidence(peeledVerticesOfEdges, peeledEdgesOfFaces);
end);

BindGlobal( "__SIMPLICIAL_DiskSymbol_FindSubcomponents",
function(disk)
    local subdisks, subdisk, trees, tree, separator, vertexComponentLinks,
          v, e, vertexHasIsolatedEdge, vertexSCCs, vertexIsTreeComponent,
          verts, treeVerticesOfEdges, treeComplex,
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
    vertexIsTreeComponent := [];
    vertexComponentLinks  := [];
    for v in Vertices(disk) do
        Add(vertexIsTreeComponent, false, v);
        Add(vertexComponentLinks , []   , v);

        if   Length(vertexSCCs[v]) >= 2 then
            vertexIsTreeComponent[v] := true;

            vertexComponentLinks[v] := vertexSCCs[v];
        elif vertexHasIsolatedEdge[v] and Length(vertexSCCs[v]) = 1 then
            vertexIsTreeComponent[v] := true;

            Add(vertexComponentLinks[v], vertexSCCs[v][1]);
        elif Length(vertexSCCs[v]) = 0 then
            vertexIsTreeComponent[v] := true;
        fi;
    od;

    # Derive trees
    #
    treeVerticesOfEdges := [];
    for e in [1..Length(VerticesOfEdges(disk))] do
        if not IsBound(VerticesOfEdges(disk)[e]) then
            continue;
        fi;
        verts := VerticesOfEdge(disk, e);

        if not ForAll( verts, v -> vertexIsTreeComponent[v] ) then
            continue;
        fi;

        Add(treeVerticesOfEdges, verts, e);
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
function(disk, core, firstVertex, firstEdge)
    local coreCycle, startFaces, v, e, f;

    startFaces := Filtered( FacesOfEdge(disk, firstEdge),
        g -> ForAny( VerticesOfFace(disk, g), w -> IsBoundaryVertex(disk, w) ) );
    if Length(startFaces) = 0 then
        Error("firstEdge is not on the disks boundary walk");
    fi;
    f := startFaces[1];

    coreCycle := [];
    v := firstVertex;
    e := firstEdge;
    repeat
        Add(coreCycle, v);
        v := OtherVertexOfEdge(disk, v, e);

        # Find the next edge of the cycle in the core.
        repeat
            # Reference the edge between two boundary faces as e.
            e := OtherEdgeOfVertexInFace(disk, v, e, f);
            # it is possible that e is in core, so we need to check that.
            # if it is, then we need to handle it.
            if not e in Edges(core) then
                # Step to the next face
                f := NeighbourFaceByEdge(disk, f, e);
            fi;
        until e in Edges(core);
    until v = firstVertex and e = firstEdge;

    return coreCycle;
end);

BindGlobal( "__SIMPLICIAL_DiskSymbol_BuildSymbol",
function(disk, firstVertex, firstEdge)
    local allSubdisks, boundaryVertexPathOfDisk, boundaryVertexDegreesOfDisk,
          pathDataOfDisk, layerConnects, componentLinksOfDisk, layerCoreCycles,
          hookVertsByLooseVertOfDisk, diskQueue, queueElem,
          boundaryWalkRes, findSubcompsRes, boundaryVertexPath, boundaryEdgePath,
          boundaryFacePath, boundaryVertexDegrees, faceByBoundaryEdge, newfirstVertex,
          newFirstEdge,
          coreComplex, subdisks, subdisk, trees, tree, newComponentLinks, looseVerticesByTree,
          looseVerts, hookVertsByLooseVert, diskComponentLinks, hookLayerRet,
          hookVertex, newTreeCycles, coreCycle, link, i, predPos, predVertex;
        
    allSubdisks := [];

    boundaryVertexPathOfDisk    := [];
    boundaryVertexDegreesOfDisk := [];

    layerConnects   := [];
    componentLinksOfDisk  := [[]]; # first disk does not have any subcomponents.
    layerCoreCycles := [[]]; # first disk does not have any trees.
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
        boundaryVertexDegrees := boundaryWalkRes[4];
        faceByBoundaryEdge    := boundaryWalkRes[5];
        #
        Add(boundaryVertexPathOfDisk   , boundaryVertexPath);
        Add(boundaryVertexDegreesOfDisk, boundaryVertexDegrees);

        if Length(Faces(disk)) = 1 then
            # TODO: what is the correct way of handling disks containing
            # just one face?
            continue;
        fi;

        coreComplex := __SIMPLICIAL_DiskSymbol_BuildCore(disk, boundaryVertexPath);
        if Length(Vertices(coreComplex)) <= 1 then
            # TODO: what is the correct way of handling disks whose
            # core is empty?
            continue;
        fi;
        #
        findSubcompsRes := __SIMPLICIAL_DiskSymbol_FindSubcomponents(coreComplex);
        #
        subdisks            := findSubcompsRes[1];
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
        # Compute the layer's core hook to the shell.
        hookLayerRet := __SIMPLICIAL_DiskSymbol_HookLayer( disk, # shell
                                                           coreComplex,
                                                           boundaryVertexPath,
                                                           boundaryEdgePath );
        #
        hookVertex  := hookLayerRet[1];
        firstVertex := hookLayerRet[2];
        firstEdge   := hookLayerRet[3];
        #
        Add(layerConnects, [hookVertex, firstVertex, firstEdge]);

        # Compute the core's cycle
        coreCycle := __SIMPLICIAL_DiskSymbol_ComputeCoreCycle(
                        disk,
                        coreComplex,
                        firstVertex,
                        firstEdge
                        );
        #
        Add(layerCoreCycles, coreCycle);

        # Add each subdisk to queue.
        for subdisk in subdisks do
            # The first vertex of a subdisk is the component link.
            for link in newComponentLinks do
                if not IsBound(link) then
                    continue;
                fi;

                if Position(subdisks, subdisk) in link then
                    firstVertex := Position(newComponentLinks, link);
                    break;
                fi;
            od;

            # The first edge is the edge connecting the predecessor vertex the first vertex
            # and the first vertex itself from the core cycle while both vertices are in subdisk.
            #
            firstEdge := -1;
            #
            for i in [1..Length(coreCycle)] do
                if i = Length(coreCycle) then
                    predPos := 1;
                else
                    predPos := i+1;
                fi;
                #
                if coreCycle[predPos] <> firstVertex then
                    continue;
                fi;

                predVertex := coreCycle[predPos];
                #
                # predVertex might not be in subdisk.
                if not predVertex in Vertices(subdisk) then
                    continue;
                fi;
                #
                firstEdge := Intersection(
                                EdgesOfVertex(subdisk, firstVertex),
                                EdgesOfVertex(subdisk, predVertex)
                            )[1];

                break;
            od;

            if firstEdge = -1 then
                Error("did not find first edge for subdisk");
            fi;

            Add(diskQueue, [subdisk, firstVertex, firstEdge]);
        od;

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

    # TODO: compute the code.

    return Error("Not implemented yet\n");
end);


InstallMethod( DiskSymbolOfSimplicialComplex,
"for a simplicial complex and two positive integers",
[IsSimplicialComplex, IsPosInt, IsPosInt],
function(complex, firstVertex, firstEdge)
    # Check if complex is a simplicial disk
    if   not IsSimplicialSurface(complex) then
        Error("DiskSymbolOfSimplicialComplex: complex must be a simplicial surface\n");
    elif EulerCharacteristic(complex) <> 1 then
        Error("DiskSymbolOfSimplicialComplex: euler characteristic of complex must be equal to 1\n");
    elif not IsClosedComplex(complex)      then
        Error("DiskSymbolOfSimplicialComplex: complex must be closed\n");
    elif not IsConnectedComplex(complex)   then
        Error("DiskSymbolOfSimplicialComplex: complex must be connected\n");
    fi;

    if   not IsBoundaryVertex(complex, firstVertex) then
        Error(Concatenation("DiskSymbolOfSimplicialComplex: given value for argument ",
                            "firstVertex must be a boundary vertex of given complex\n"));
    elif not IsBoundaryEdge  (complex, firstEdge  ) then
        Error(Concatenation("DiskSymbolOfSimplicialComplex: given value for argument ",
                            "firstEdge must be a boundary edge of given complex\n"));
    fi;

    return DiskSymbolOfSimplicialComplexNC(complex, firstVertex, firstEdge);
end);


InstallMethod( DiskSymbolOfSimplicialComplexNC,
"for a simplicial complex and two positive integers",
[IsSimplicialComplex, IsPosInt, IsPosInt],
function(complex, firstVertex, firstEdge)
    local complexCpy;

    complexCpy := ShallowCopy(complex);

    __SIMPLICIAL_DiskSymbol_BuildSymbol(complexCpy, firstVertex, firstEdge);
end);