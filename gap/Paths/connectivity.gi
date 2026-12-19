##      Connectivity
##

InstallMethod( ConnectedComponents, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex],
    function(complex)
        return ConnectedComponentsAttributeOfComplex(complex);
    end
);
InstallMethod( StronglyConnectedComponents, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex],
    function(complex)
        return StronglyConnectedComponentsAttributeOfComplex(complex);
    end
);

InstallMethod( NumberOfConnectedComponents, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex],
    function(complex)
        return Length(ConnectedComponentsAttributeOfComplex(complex));
    end
);
InstallMethod( NumberOfStronglyConnectedComponents,
    "for a twisted polygonal complex", [IsTwistedPolygonalComplex],
    function(complex)
        return Length(StronglyConnectedComponentsAttributeOfComplex(complex));
    end
);

##
## Ordinary components connect edges through shared vertices.
## Strong components connect faces through shared edges.
BindGlobal( "__SIMPLICIAL_AbstractConnectedComponent", 
    function( elements, compOfElements, start )
        local change, component, internals, el;

        # The component contains start
        component := [ start ];
        # Modify the elements to remove everything that is added already
        elements := Difference( elements, component );
        # Save a set of internal components (by which the elements are connected)
        internals := compOfElements[start];

        change := true;
        while change do
            change := false;

            for el in elements do
                if Intersection( internals, compOfElements[el] ) <> [] then
                    change := true;
                    internals := Union( internals, compOfElements[el] );
                    elements := Difference( elements, [el] );
                    Add(component, el);
                fi;
            od;
        od;

        return Set(component);
    end
);

##
## general connectivity
##
InstallMethod( IsConnectedComplex, "for a twisted polygonal complex", [IsTwistedPolygonalComplex], 
    function(complex)
        local component;

        if IsEmpty(Edges(complex)) then
            return NumberOfVertices(complex) <= 1;
        fi;
        if not IsEmpty(IsolatedVertices(complex)) then
            return false;
        fi;

        component := __SIMPLICIAL_AbstractConnectedComponent(
            Edges(complex), VerticesOfEdges(complex), Edges(complex)[1] );
        return Length(component) = NumberOfEdges(complex);
    end
);
InstallImmediateMethod( IsConnectedComplex,
    IsTwistedPolygonalComplex and HasConnectedComponentsAttributeOfComplex, 0,
    complex -> Length(ConnectedComponentsAttributeOfComplex(complex)) <= 1
);
AddPropertyIncidence( SIMPLICIAL_ATTRIBUTE_SCHEDULER,
    "IsConnectedComplex", ["ConnectedComponentsAttributeOfComplex"]);

InstallMethod( IsConnectedSurface, "for a surface", [IsPolygonalSurface], 
    function(surf)
        return IsConnectedComplex(surf);
    end
);

InstallMethod( IsStronglyConnectedComplex, "for a twisted polygonal complex", [IsTwistedPolygonalComplex],
    function(complex)
	local component;

        if NumberOfFaces(complex) = 0 then
            return true;
        fi;

        component := __SIMPLICIAL_AbstractConnectedComponent( 
                        Faces(complex), EdgesOfFaces(complex), 
                        Faces(complex)[1] );
        return Length( component ) = NumberOfFaces(complex);
    end
);
InstallImmediateMethod( IsStronglyConnectedComplex, 
    IsTwistedPolygonalComplex and HasStronglyConnectedComponentsAttributeOfComplex, 0, 
    function(complex)
	local components;

	components := StronglyConnectedComponentsAttributeOfComplex(complex);
	return Length(components) <= 1;
    end
);

# In a face-pure complex every ordinary component contains a face.
InstallImmediateMethod( IsStronglyConnectedComplex,
    IsTwistedPolygonalComplex and IsFacePure and HasIsConnectedComplex, 0,
    function(complex)
        if not IsConnectedComplex(complex) then
            return false;
        fi;
        TryNextMethod();
    end
);

InstallMethod( IsStronglyConnectedSurface, "for a surface", [IsPolygonalSurface],
    function(surf)
        return IsStronglyConnectedComplex(surf);
    end
);

##
## components
##
InstallMethod( ConnectedComponentOfFaceNC, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex, IsPosInt],
    function(complex, face)
        local faceEdges, connectedEdges, verticesOfEdges, subVerticesOfEdges,
              edgesOfFaces, subEdgesOfFaces, e, f, subComp;

        faceEdges := EdgesOfFace(complex, face);

        # Do BFS on vertex-edge relation starting from a vertex of face
        # and find all reachable vertices and collect all edges of reachable vertices
        connectedEdges := __SIMPLICIAL_AbstractConnectedComponent( 
                        Edges(complex),
                        VerticesOfEdges(complex), 
                        faceEdges[1] );

        verticesOfEdges := VerticesOfEdges(complex);
        subVerticesOfEdges := [];
        for e in connectedEdges do
            Add(subVerticesOfEdges, verticesOfEdges[e], e);
        od;

        edgesOfFaces := EdgesOfFaces(complex);
        subEdgesOfFaces := [];
        for f in Union(FacesOfEdges(complex){connectedEdges}) do
            Add(subEdgesOfFaces, edgesOfFaces[f], f);
        od;

        subComp := PolygonalComplexByDownwardIncidenceNC( subVerticesOfEdges,
                                                          subEdgesOfFaces );

        # this component is connected by construction, so we set the property
        SetIsConnectedComplex( subComp, true );
        return subComp;
    end
);
InstallMethod( ConnectedComponentOfFaceNC, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex and IsConnectedComplex, IsPosInt],
    function(complex, f)
	return complex; # A connected surface has only one connected component
    end
);
InstallMethod( ConnectedComponentOfFace, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex, IsPosInt],
    function(complex, face)
	local faceList, faces, points, comp, change, faceNr, subsurf;

        __SIMPLICIAL_CheckFace(complex, face, "ConnectedComponentOfFace");

	return ConnectedComponentOfFaceNC( complex, face);
    end
);

InstallMethod( StronglyConnectedComponentOfFaceNC, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex, IsPosInt],
    function(complex, face)
        local comp, subsurf;

        comp := __SIMPLICIAL_AbstractConnectedComponent(
                    Faces(complex), EdgesOfFaces(complex), face );

        subsurf := SubcomplexByFacesNC( complex, comp);
        # this component is strongly connected by construction, so we set the property
        SetIsStronglyConnectedComplex( subsurf, true );
        return subsurf;
    end
);
InstallMethod( StronglyConnectedComponentOfFaceNC, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex and IsFacePure and IsStronglyConnectedComplex, IsPosInt],
    function(complex, face)
	return complex; # A strongly connected surface has only one strongly connected component
    end
);
InstallMethod( StronglyConnectedComponentOfFace, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex, IsPosInt],
    function(complex, face)
	local faceList, faces, points, comp, change, faceNr, subsurf;

	__SIMPLICIAL_CheckFace(complex, face, "StronglyConnectedComponentOfFace");

	return StronglyConnectedComponentOfFaceNC( complex, face);
    end
);


InstallMethod( ConnectedComponentOfFaceNC, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex and HasConnectedComponentsAttributeOfComplex,
        IsPosInt],
    function( complex, face )
	local conCom, comp;

	conCom := ConnectedComponentsAttributeOfComplex(complex);
	for comp in conCom do
	    if face in Faces(comp) then
		return comp;
	    fi;
	od;
	Error("ConnectedComponentOfFace: Internal error in ConnectedComponents.");
    end
);


InstallMethod( StronglyConnectedComponentOfFaceNC, "for a twisted polygonal complex",
    [IsTwistedPolygonalComplex and HasStronglyConnectedComponentsAttributeOfComplex, IsPosInt],
    function(complex, face)
	local conCom, comp;

	conCom := StronglyConnectedComponentsAttributeOfComplex(complex);
	for comp in conCom do
	    if face in Faces(comp) then
		return comp;
	    fi;
	od;
	Error("StronglyConnectedComponentOfFace: Internal error in StronglyConnectedComponents.");
    end
);


InstallMethod( ConnectedComponentsAttributeOfComplex,
    "for a twisted polygonal complex", [IsTwistedPolygonalComplex],
    function(complex)
        local faces, components, component, remaining, v, edges, voes, e;

        faces := Faces(complex);
        components := [];
        while not IsEmpty(faces) do
            component := ConnectedComponentOfFace(complex, faces[1]);
            Add(components, component);
            faces := Difference(faces, Faces(component));
        od;

        # A face walk misses isolated vertices and entire components without faces.
        remaining := Difference(Edges(complex), Union(List(components, Edges)));
        for v in IsolatedVertices(complex) do
            Add(components, SimplicialComplexByDownwardIncidence([v], [], []));
        od;
        while not IsEmpty(remaining) do
            edges := __SIMPLICIAL_AbstractConnectedComponent(
                remaining, VerticesOfEdges(complex), remaining[1] );
            voes := [];
            for e in edges do
                voes[e] := VerticesOfEdge(complex, e);
            od;
            Add(components, PolygonalComplexByDownwardIncidenceNC(voes, []));
            remaining := Difference(remaining, edges);
        od;
        return components;
    end
);
InstallImmediateMethod( ConnectedComponentsAttributeOfComplex,
    IsTwistedPolygonalComplex and IsConnectedComplex and HasVerticesAttributeOfComplex, 0,
    function(complex)
        if IsEmpty(VerticesAttributeOfComplex(complex)) then
            return [];
        fi;
        return [complex];
    end
);

InstallMethod( StronglyConnectedComponentsAttributeOfComplex,
    "for a twisted polygonal complex", [IsTwistedPolygonalComplex],
    function(complex)
	local faces, comp, f, component;

	faces := Faces(complex);
	comp := [ ];
	while Length(faces) > 0 do
	    f := faces[1];
            component := StronglyConnectedComponentOfFace(complex,f);
	    Append( comp, [component] );
	    faces := Difference( faces, Faces(component) );
	od;

	return comp;
    end
);
InstallImmediateMethod( StronglyConnectedComponentsAttributeOfComplex,
    IsTwistedPolygonalComplex and IsFacePure and IsStronglyConnectedComplex and HasFaces, 0,
    function(complex)
        if IsEmpty(Faces(complex)) then
            return [];
        fi;
        return [complex];
    end
);


##
## After implementing connectivity and strong connectivity for themselves, we
## also want to work with the connection between them. We start with the
## direction "strongly connected"->"connected"
InstallImmediateMethod( IsConnectedComplex, 
    IsTwistedPolygonalComplex and HasStronglyConnectedComponentsAttributeOfComplex and HasIsFacePure, 0, 
    function( complex )
        local components;

        components := StronglyConnectedComponentsAttributeOfComplex(complex);
        if Length(components) <= 1 and IsFacePure(complex) then
            return true;
        fi;

        # If there is more than one path-connected component, the structure
        # might still be connected.
        TryNextMethod();
    end
);
AddPropertyIncidence( SIMPLICIAL_ATTRIBUTE_SCHEDULER,
    "IsConnectedComplex", ["StronglyConnectedComponentsAttributeOfComplex", "IsFacePure"]);

InstallMethod( ConnectedComponentsAttributeOfComplex,
    "for a face-pure complex with known strongly connected components",
    [IsTwistedPolygonalComplex and IsFacePure and HasStronglyConnectedComponentsAttributeOfComplex],
    function(complex)
        local strong, vertices, remaining, components, group, faces;

        # Only in a face-pure complex do the strong components cover all cells.
        strong := StronglyConnectedComponents(complex);
        vertices := List(strong, VerticesAttributeOfComplex);
        remaining := [1..Length(strong)];
        components := [];
        while not IsEmpty(remaining) do
            group := __SIMPLICIAL_AbstractConnectedComponent(
                remaining, vertices, remaining[1]);
            faces := Union(List(strong{group}, Faces));
            Add(components, SubcomplexByFacesNC(complex, faces));
            remaining := Difference(remaining, group);
        od;
        return components;
    end
);

InstallMethod( StronglyConnectedComponentsAttributeOfComplex, 
    "for a twisted polygonal complex with connected components",
    [ IsTwistedPolygonalComplex and HasConnectedComponentsAttributeOfComplex ],
    function( complex )
        local comp, pathComp, s;

        comp := ConnectedComponentsAttributeOfComplex(complex);

        # If we only have one component, this method offers no benefit
        if Length(comp) = 1 then
            TryNextMethod();
        fi;

        pathComp := [];
        for s in comp do
            Append( pathComp, StronglyConnectedComponentsAttributeOfComplex( s ) );
        od;

        return pathComp;
    end
);

## For surfaces the connected and strongly connected components coincide.
InstallMethod( ConnectedComponentsAttributeOfComplex,
    "for a twisted polygonal surface with strongly connected components",
    [IsTwistedPolygonalSurface and HasStronglyConnectedComponentsAttributeOfComplex ],
    function(surf)
        return StronglyConnectedComponentsAttributeOfComplex(surf);
    end
);
InstallMethod( StronglyConnectedComponentsAttributeOfComplex, 
    "for a twisted polygonal surface with connected components",
    [IsTwistedPolygonalSurface and 
        HasConnectedComponentsAttributeOfComplex ],
    function(surf)
        return ConnectedComponentsAttributeOfComplex(surf);
    end
);

##
##      End of connectivity
##
#######################################


