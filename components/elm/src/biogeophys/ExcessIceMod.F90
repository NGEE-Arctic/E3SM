module ExcessIceMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Routines for updating soil layer geometry (dz, z, zi) based on excess ice
  ! content in polygon tundra columns. When excess ice is present, layers are
  ! physically larger than the reference (mineral-soil-only) thickness; as ice
  ! melts (thermokarst), layers compress back toward their reference thickness.
  !
  ! Core formula:
  !   dz(c,j) = dz_ref(c,j) + excess_ice(c,j) / denice
  !
  ! !USES:
  use shr_kind_mod   , only : r8 => shr_kind_r8
  use elm_varpar     , only : nlevgrnd
  use elm_varcon     , only : denice
  use elm_varctl     , only : use_polygonal_tundra, excess_ice_init_mode
  use elm_varctl     , only : prescribed_excess_ice_buffer, prescribed_excess_ice_bottom
  use elm_varctl     , only : prescribed_excess_ice_year, iulog, nsrest, nsrStartup
  use elm_time_manager, only : get_curr_date
  use shr_infnan_mod , only : isnan => shr_infnan_isnan
  use abortutils     , only : endrun
  use shr_log_mod    , only : errMsg => shr_log_errMsg
  use decompMod      , only : bounds_type
  use GridcellType   , only : grc_pp
  use LandunitType   , only : lun_pp
  use ColumnType     , only : col_pp
  use ColumnDataType , only : col_ws
  !
  ! !PUBLIC TYPES:
  implicit none
  save
  private
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: inflate_layers_from_excess_ice
  public :: prescribe_excess_ice_from_surface
  public :: recompute_layer_geometry
  !------------------------------------------------------------------------

contains

  !------------------------------------------------------------------------
  subroutine prescribe_excess_ice_from_surface(bounds, baseline_alt)
    !
    ! Apply a mapped excess-ice profile once when the transient initial
    ! condition is read. EXCESS_ICE_BULK_FRAC is
    !
    !   F = V_excess / V_total.
    !
    ! The column state is represented relative to the undeformed mineral-soil
    ! matrix, so the required excess-volume to matrix-volume ratio is
    !
    !   R = V_excess / V_matrix = F / (1-F).
    !
    ! R is prescribed between baseline_alt + buffer and the lesser of the
    ! requested bottom depth and the column bedrock limit. Intersections are
    ! evaluated in reference coordinates, including partial boundary layers.
    !
    type(bounds_type), intent(in) :: bounds
    real(r8), intent(in)          :: baseline_alt(bounds%begc:)
    !
    integer  :: c, g, j, l, nlevbed
    integer  :: year, mon, day, tod
    real(r8) :: bulk_frac, matrix_ratio
    real(r8) :: profile_top, profile_bottom
    real(r8) :: overlap, layer_top, layer_bottom
    !-----------------------------------------------------------------------

    if (trim(excess_ice_init_mode) /= 'surface_transient') return

    ! Only a startup that reads finidat may create the mapped profile. This
    ! prevents same-case continuation restarts from recreating melted ice.
    if (nsrest /= nsrStartup) return

    call get_curr_date(year, mon, day, tod)
    if (year /= prescribed_excess_ice_year) return

    do c = bounds%begc, bounds%endc
       if (.not. col_pp%active(c)) cycle
       l = col_pp%landunit(c)
       if (.not. (use_polygonal_tundra .and. lun_pp%ispolygon(l))) cycle
       if (col_ws%excess_ice_prescribed(c) == 1) cycle

       g = col_pp%gridcell(c)
       bulk_frac = grc_pp%excess_ice_bulk_frac(g)

       if (isnan(bulk_frac) .or. bulk_frac < 0._r8 .or. bulk_frac >= 1._r8) then
          write(iulog,*) 'Invalid mapped excess-ice fraction: column=', c, &
               ' gridcell=', g, ' value=', bulk_frac
          call endrun(msg='prescribe_excess_ice_from_surface: invalid bulk fraction'// &
               errMsg(__FILE__, __LINE__))
       end if

       ! Replace, rather than add to, any profile carried by the spinup
       ! initial condition.
       col_ws%excess_ice(c,:) = 0._r8
       col_ws%excess_ice_volfrac(c,:) = 0._r8

       if (bulk_frac == 0._r8) then
          col_ws%excess_ice_prescribed(c) = 1
          cycle
       end if

       nlevbed = col_pp%nlevbed(c)
       profile_bottom = min(prescribed_excess_ice_bottom, &
            col_pp%zi_ref(c,nlevbed))

       if (isnan(baseline_alt(c)) .or. baseline_alt(c) <= 0._r8 .or. &
           baseline_alt(c) >= profile_bottom) then
          write(iulog,*) 'Invalid baseline ALT for mapped excess ice: column=', c, &
               ' ALT=', baseline_alt(c), ' bottom=', profile_bottom
          call endrun(msg='prescribe_excess_ice_from_surface: invalid baseline ALT'// &
               errMsg(__FILE__, __LINE__))
       end if

       profile_top = baseline_alt(c) + prescribed_excess_ice_buffer
       if (profile_top >= profile_bottom) then
          write(iulog,*) 'No vertical interval for mapped excess ice: column=', c, &
               ' top=', profile_top, ' bottom=', profile_bottom
          call endrun(msg='prescribe_excess_ice_from_surface: empty placement interval'// &
               errMsg(__FILE__, __LINE__))
       end if

       matrix_ratio = bulk_frac / (1._r8 - bulk_frac)

       do j = 1, nlevbed
          layer_top    = col_pp%zi_ref(c,j-1)
          layer_bottom = col_pp%zi_ref(c,j)
          overlap = max(0._r8, min(layer_bottom, profile_bottom) - &
                                  max(layer_top, profile_top))
          if (overlap > 0._r8) then
             col_ws%excess_ice(c,j) = denice * matrix_ratio * overlap
             col_ws%excess_ice_volfrac(c,j) = matrix_ratio * overlap / &
                  col_pp%dz_ref(c,j)
          end if
       end do

       col_ws%excess_ice_prescribed(c) = 1
       write(iulog,*) 'Applied mapped excess ice: column=', c, &
            ' F=', bulk_frac, ' reference top=', profile_top, &
            ' reference bottom=', profile_bottom
    end do

  end subroutine prescribe_excess_ice_from_surface

  !------------------------------------------------------------------------
  subroutine inflate_layers_from_excess_ice(bounds)
    !
    ! !DESCRIPTION:
    ! Called once after col_ws%Init (or after restart read) to set deformed
    ! dz, z, zi for polygon tundra columns based on their current excess ice.
    ! All other column types are left unchanged.
    !
    ! !ARGUMENTS:
    type(bounds_type), intent(in) :: bounds
    !
    ! !LOCAL VARIABLES:
    integer :: c, l
    !-----------------------------------------------------------------------

    do c = bounds%begc, bounds%endc
       if (.not. col_pp%active(c)) cycle
       l = col_pp%landunit(c)
       if (.not. (use_polygonal_tundra .and. lun_pp%ispolygon(l))) cycle
       call recompute_layer_geometry(c)
    end do

  end subroutine inflate_layers_from_excess_ice

  !------------------------------------------------------------------------
  subroutine recompute_layer_geometry(c)
    !
    ! !DESCRIPTION:
    ! Update dz, z, zi for column c from dz_ref and current excess_ice.
    ! Snow layers (indices <= 0) are not touched.
    ! Should only be called for active polygon tundra columns.
    !
    ! !ARGUMENTS:
    integer, intent(in) :: c
    !
    ! !LOCAL VARIABLES:
    integer  :: j
    real(r8) :: exice_thk ! thickness (m) of excess ice in layer j
    real(r8) :: exice_abv ! cumulative excess-ice thickness (m) in layers above j; this is
                          ! the downward displacement of layer j's whole reference position
    real(r8) :: frac      ! fractional position (unitless) of the reference node z_ref(c,j)
                          
    !-----------------------------------------------------------------------

    exice_abv = 0._r8
    do j = 1, nlevgrnd
       exice_thk = col_ws%excess_ice(c,j) / denice
       frac      = (col_pp%z_ref(c,j) - col_pp%zi_ref(c,j-1)) / col_pp%dz_ref(c,j)

       col_pp%dz(c,j) = col_pp%dz_ref(c,j) + exice_thk
       ! Layer j is pushed down by all the excess ice above it, and its node sits
       ! frac of the way through its own (now inflated) thickness.
       col_pp%z(c,j)  = col_pp%z_ref(c,j)  + exice_abv + frac * exice_thk
       col_pp%zi(c,j) = col_pp%zi_ref(c,j) + exice_abv + exice_thk

       exice_abv = exice_abv + exice_thk
    end do
    col_pp%zi(c,0) = col_pp%zi_ref(c,0)

  end subroutine recompute_layer_geometry

end module ExcessIceMod
