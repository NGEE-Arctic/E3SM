module landunit_varcon

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Module containing landunit indices and associated variables and routines.
  !
  ! !USES:
#include "shr_assert.h"
    use shr_kind_mod, only : r8 => shr_kind_r8
    use elm_varctl, only : use_polygonal_tundra, unified_polygonal_tundra
  !
  !
  ! !PUBLIC TYPES:
  implicit none
  save
  private
  
  !------------------------------------------------------------------
  ! Initialize landunit type constants
  !------------------------------------------------------------------

  integer, parameter, public :: istsoil    = 1  !soil         landunit type (natural vegetation)
  integer, parameter, public :: istcrop    = 2  !crop         landunit type
  integer, parameter, public :: istice     = 3  !land ice     landunit type (glacier)
  integer, parameter, public :: istice_mec = 4  !land ice (multiple elevation classes) landunit type
  integer, parameter, public :: istdlak    = 5  !deep lake    landunit type (now used for all lakes)
  integer, parameter, public :: istwet     = 6  !wetland      landunit type (swamp, marsh, etc.)

  integer, parameter, public :: isturb_MIN = 7  !minimum urban type index
  integer, parameter, public :: isturb_tbd = 7  !urban tbd    landunit type
  integer, parameter, public :: isturb_hd  = 8  !urban hd     landunit type
  integer, parameter, public :: isturb_md  = 9  !urban md     landunit type
  integer, parameter, public :: isturb_MAX = 9  !maximum urban type index
  integer, parameter, public :: istpolygon = 10 ! polygonal tundra landunit type 

  integer, parameter, public :: max_lunit  = 10  !maximum value that lun_pp%itype can have
                                        !(i.e., largest value in the above list)
  integer, parameter, public :: max_non_poly_lunit = 9 ! maximum non-polygonal tundra land unit

  integer, parameter, public                   :: landunit_name_length = 40  ! max length of landunit names
  character(len=landunit_name_length), allocatable, public  :: landunit_names(:)  ! name of each landunit type

  ! land unit polygonal ground types
  integer, parameter, public :: ipolygon        = 1     ! unified polygons
  integer, parameter, public :: max_polygon = 1  !maximum value that lun_pp%polygontype can have
                                                 !(i.e., largest value in the above list)

  integer, parameter, public                   :: polygon_name_length = 40  ! max length of landunit names
  character(len=polygon_name_length), public   :: polygon_names(max_polygon)! name of each landunit type

  ! Unified-polygon LCP-to-HCP endmembers. Relief and excluded volume evolve
  ! together: gamma(DI) = v_ex(DI)/r_x(DI) = 1/2 + DI/6.
  real(r8), parameter, public :: polygon_lcp_relief = 0.3_r8
  real(r8), parameter, public :: polygon_hcp_relief = 0.6_r8
  real(r8), parameter, public :: degradation_subsidence_scale = 0.4_r8
  real(r8), parameter, public :: polygon_lcp_depression_depth = 0.15_r8
  real(r8), parameter, public :: polygon_hcp_depression_depth = 0.05_r8

  ! Surface-file DI retained until the gridcell/topounit hierarchy can be
  ! mapped onto allocated polygon columns.
  real(r8), pointer, public :: degradation_index_surface(:,:) => null()


  ! parameters that depend on the above constants

  integer, parameter, public :: numurbl = isturb_MAX - isturb_MIN + 1   ! number of urban landunits

  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: landunit_varcon_init  ! initialize constants in this module
  public :: landunit_is_special   ! returns true if this is a special landunit
  public :: polygon_degradation_from_subsidence
  public :: polygon_microtopography_from_di
  
  !
  ! !PRIVATE MEMBER FUNCTIONS:
  private :: set_landunit_names   ! set the landunit_names vector
  private :: set_polygon_names    ! set the polygon_names vector

!-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  pure function polygon_degradation_from_subsidence(di_initial, subsidence) result(di)
    !$acc routine seq
    ! Current degradation state. DI at transient initialization comes from
    ! the surface dataset; subsequent excess-ice-loss subsidence advances it.
    real(r8), intent(in) :: di_initial
    real(r8), intent(in) :: subsidence
    real(r8)             :: di

    di = min(1._r8, max(0._r8, di_initial + &
         max(0._r8, subsidence) / degradation_subsidence_scale))
  end function polygon_degradation_from_subsidence

  !-----------------------------------------------------------------------
  pure subroutine polygon_microtopography_from_di(di, r_x, gamma, v_ex, d_dep)
    !$acc routine seq
    !   r_x   = 0.3 + 0.3*DI m
    !   gamma = 0.5 + DI/6
    !   v_ex  = r_x*gamma (0.15 m at DI=0; 0.4 m at DI=1)
    !   d_dep = 0.15 - 0.10*DI m
    real(r8), intent(in)  :: di
    real(r8), intent(out) :: r_x
    real(r8), intent(out) :: gamma
    real(r8), intent(out) :: v_ex
    real(r8), intent(out) :: d_dep
    real(r8)              :: di_bounded

    di_bounded = min(1._r8, max(0._r8, di))
    r_x   = polygon_lcp_relief + di_bounded * &
         (polygon_hcp_relief - polygon_lcp_relief)
    gamma = 0.5_r8 + di_bounded / 6._r8
    v_ex  = r_x * gamma
    d_dep = polygon_lcp_depression_depth + di_bounded * &
         (polygon_hcp_depression_depth - polygon_lcp_depression_depth)
  end subroutine polygon_microtopography_from_di
  
  !-----------------------------------------------------------------------
  subroutine landunit_varcon_init()
    !
    ! !DESCRIPTION:
    ! Initialize constants in landunit_varcon
    !
    ! !USES:
    !
    ! !ARGUMENTS:
    !
    ! !LOCAL VARIABLES:
    
    character(len=*), parameter :: subname = 'landunit_varcon_init'
    !-----------------------------------------------------------------------
    
    call set_landunit_names()
    call set_polygon_names()

  end subroutine landunit_varcon_init
  
  !-----------------------------------------------------------------------
  function landunit_is_special(ltype) result(is_special)
    !
    ! !DESCRIPTION:
    ! Returns true if the landunit type ltype is a special landunit; returns false otherwise
    !
    ! !USES:
    !
    ! !ARGUMENTS:
    logical :: is_special  ! function result
    integer :: ltype       ! landunit type of interest
    !
    ! !LOCAL VARIABLES:

    character(len=*), parameter :: subname = 'landunit_is_special'
    !-----------------------------------------------------------------------

    SHR_ASSERT((ltype >= 1 .and. ltype <= max_lunit), subname//': ltype out of bounds')

    if (ltype == istsoil .or. ltype == istcrop) then
       is_special = .false.
    else
       is_special = .true.
    end if

  end function landunit_is_special

  subroutine set_polygon_names
    !
    ! !DESCRIPTION:
    ! Set the polygon_names vector
    !
    ! !USES:
    use shr_sys_mod, only : shr_sys_abort
    !
    character(len=*), parameter :: not_set = 'NOT_SET'
    character(len=*), parameter :: subname = 'set_polygon_names'
    !-----------------------------------------------------------------------
    
    polygon_names(:) = not_set

    polygon_names(ipolygon) = 'polygonal_tundra'

    if (any(polygon_names == not_set)) then
       call shr_sys_abort(trim(subname)//': Not all polygon names set')
    end if
 
  end subroutine set_polygon_names

  !-----------------------------------------------------------------------
  subroutine set_landunit_names
    !
    ! !DESCRIPTION:
    ! Set the landunit_names vector
    !
    ! !USES:
    use shr_sys_mod, only : shr_sys_abort

    !
    character(len=*), parameter :: not_set = 'NOT_SET'
    character(len=*), parameter :: subname = 'set_landunit_names'
    !-----------------------------------------------------------------------

    if (use_polygonal_tundra) then
      if (unified_polygonal_tundra) then
        allocate(landunit_names(max_lunit))
      else
        allocate(landunit_names(max_lunit - 1))
      end if
    else
      allocate(landunit_names(max_non_poly_lunit))
    end if

    landunit_names(:) = not_set

    landunit_names(istsoil) = 'vegetated_or_bare_soil'
    landunit_names(istcrop) = 'crop'
    landunit_names(istice) = 'landice'
    landunit_names(istice_mec) = 'landice_multiple_elevation_classes'
    landunit_names(istdlak) = 'deep_lake'
    landunit_names(istwet) = 'wetland'
    landunit_names(isturb_tbd) = 'urban_tbd'
    landunit_names(isturb_hd) = 'urban_hd'
    landunit_names(isturb_md) = 'urban_md'
    if (use_polygonal_tundra) then
      landunit_names(istpolygon) = 'polygonal_tundra'
    end if

    if (any(landunit_names == not_set)) then
       call shr_sys_abort(trim(subname)//': Not all landunit names set')
    end if

  end subroutine set_landunit_names

end module landunit_varcon
