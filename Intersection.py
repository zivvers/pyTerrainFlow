from dataclasses import dataclass, field
from enum import Enum, auto
from typing import Optional, Tuple
import itertools
from pyglm import glm
from collections import Counter

class FeatureType(Enum):
    VERTEX = auto()
    EDGE = auto()

class EntityIntersectionType(Enum):
    COLLINEAR = auto()
    POINT = auto()
    POINT_SELF_INTERS = auto()

class GraticuleType(Enum):
    DIAG = 0 
    LON = 1
    LAT = 2

@dataclass
class Graticule:
    grat_type: GraticuleType
    e0: Tuple[int, int]
    e1: Tuple[int, int] 
    id: Optional[int] = None

    def calc_id(self, grat_type, _e0, _e1):

        x0,y0 = _e0
        x1,y1 = _e1

        print(f"pix1: {_e0}, pix2: {_e1}")
        
        match grat_type:
            case GraticuleType.DIAG:
                assert x0-y0 == x1-y1
                return x0 - y0
            case GraticuleType.LON:
                assert x0 == x1
                return x0
            case GraticuleType.LAT:
                assert y0 == y1
                return y0


    def __post_init__(self):
        self.id = self.calc_id(self.grat_type, self.e0, self.e1)


@dataclass
class EntityIntersection:
    inter_type: EntityIntersectionType
    
    #
    # only have point if 
    point: Optional[Tuple[float, float]] = None ;
    member_set: set[int] = field(default_factory=set) ;
    arr_index: Optional[int] = None ;


@dataclass
class EntityEdge:

    resolved: bool = False
    inters: list[Tuple[float, EntityIntersection]] = field(default_factory=list)


@dataclass
class Intersection:

    #
    # Mandatory params
    point: Tuple[float, float]
    mesh_feature: FeatureType
    clip_feature: FeatureType

    # Everything else
    orig_point: Optional[Tuple[float, float]] = None
    mesh_edge_index: Optional[int] = None
    mesh_edge_order: Optional[int] = None 
    mesh_vertex_index: Optional[int] = None

    arrange_index: Optional[int] = None

    letter : Optional[str] = None

    graticule: Optional[Graticule] = None
    grat_pix0: Optional[Tuple[int, int]] = None
    grat_pix1: Optional[Tuple[int, int]] = None

    # For clip polygon features we always
    # know that CW is ClipVerts[clip_poly_id(n, m), clip_poly_id(n+1, m)]
    # so we index the Clip Edge/Vertex Intersection the same?
    clip_poly_id: Optional[Tuple[int, int]] = None
    clip_poly_order: Optional[int] = None

    mesh_t: Optional[int]  = None
    clip_t: Optional[int]  = None

    degenerate: Optional[bool] = None


    @property
    def kind(self):
        return (
            self.mesh_feature.feature_type,
            self.clip_feature.feature_type,
        )

    @property
    def is_mesh_vertex_on_clip_edge(self):
        return self.kind == (
            FeatureType.VERTEX,
            FeatureType.EDGE,
        )

    @property
    def is_mesh_edge_on_clip_vertex(self):
        return self.kind == (
            FeatureType.EDGE,
            FeatureType.VERTEX,
        )

    @property
    def is_vertex_vertex(self):
        return self.kind == (
            FeatureType.VERTEX,
            FeatureType.VERTEX,
        )

    @property
    def is_edge_edge(self):
        return self.kind == (
            FeatureType.EDGE,
            FeatureType.EDGE,
        )


class ArrangeType(Enum):
    MESH = auto()
    CLIP = auto()
    INTERS = auto()
    CLIP_OVERLAP = auto()

@dataclass
class ArrangeEdge:
    # refers to the index within the 
    # all arrange vertex index
    v0: int 
    v1: int

    #
    # -1 is mesh, 0-(n-1) is clipping polys
    # <poly_id> : <ccw bool>
    #
    member_dict: dict[int, bool] = field(default_factory=dict)

    loop_label: dict[int, int] = field(default_factory=dict)
    #
    # with combined edges
    #ccw: Optional[bool] = None

    #orig_edge_index: int 
    #shape_index: int # 0 is mesh, 1 is clip

    def get_ccw_tup(self, poly_id):
        if self.member_dict.get(poly_id, False):
            v0_inside = self.v0
            v1_inside = self.v1
        else:
            v0_inside = self.v1
            v1_inside = self.v0  

        half_edge_tup = ( v0_inside, v1_inside ) 
        return half_edge_tup


@dataclass
class ArrangeHalfEdge:
    index: int
    v0: int 
    v1: int
    
    member_dict: dict[int, bool] = field(default_factory=dict)
    visited: bool = False
    
    # 
    # get the index of the half-edges twin in the opposing 
    # ArrangeVert 
    twin: Optional[int] = None

@dataclass
class ArrangeVert:
    index: int
    edges: list[ArrangeHalfEdge]
    point: Optional[ Tuple[float, float] ] = None

    #
    # if you just say [] then will be static for all ArrangeVert instances !!!
    #
    inters: list[Intersection] = field(default_factory=list)

    #
    # -1 is mesh, 0-(n-1) is clipping polys
    # <poly_id> : <self-intersecting bool>
    #
    #
    #member_dict: dict[int, bool] = field(default_factory=dict)
    member_counter : Counter[int] = field(default_factory=Counter)

    #
    #
    orig_poly_index: dict[int, int] = field(default_factory=dict)

    def add_member(self, member_id: int) -> None:
        self.member_counter[member_id] += 1

    #
    # 
    merged_to : Optional[int] = None

    self_intersecting_members: set[int] = field(default_factory=set)


@dataclass
class ArrangeFace:
    poly_id: int
    indices: list[int] = field(default_factory =list) ;


    loop_verts: set[int] = field(default_factory=set) ;
    is_inner_loop: Optional[bool] = False ;

    #
    # the polygon member and the representative "loop"
    #
    # member_loop_dict: dict[int, int] = field(default_factory=dict)
    # def set_member_loop( self, loop_counter ) :
    #    self.member_loop_dict = dict( loop_counter.copy() )      

    #
    #
    # Ahh
    #



# class EntityType(Enum):
#     SINGLE = auto()
#     OVERLAP = auto()


#
# instead of making ArrangeEdge objects and then 
# re-making, we make ArrangeEntity which can represent
# a single intersection or overlap (collinear case)
#
@dataclass
class ArrangeEntity:
    v0: int
    v1: Optional[int] = None
    
    poly_id: Optional[int] = None

    mesh_edge_owner: Optional[int] = None

    mesh_face_owner: Optional[int] = None

    #
    # -> can't actually resolve resolved: bool = False;

    #
    # DEFAULT ~CCW~!
    #
    ccw: bool = True;

    index: Optional[int] = None;


