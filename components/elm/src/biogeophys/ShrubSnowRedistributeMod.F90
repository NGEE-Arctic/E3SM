module ShrubSnowRedistributeMod

  !-----------------------------------------------------------------------
  !GAM
  ! Greta Miller 7/6/26
  ! Calculate the snow redistribution factors to be used to modify forc_snow in CanopyHydrologyMod
  ! Modeling blowing snow redistribution from grass/low vegetation to tall shrubs ("snow fence effect")
  ! Originally implemented in CESM by Lawrence and Swenson 2011
 !-----------------------------------------------------------------------

  use shr_kind_mod, only : r8 => shr_kind_r8

  implicit none
  private

  public :: init_shrub_snow_factors
  public :: compute_shrub_snow_factors
  public :: snow_factor_col
  public :: is_tall_arctic_pft

  real(r8), allocatable :: snow_factor_col(:)

contains

   logical function is_tall_arctic_pft(pft)
      integer, intent(in) :: pft

      select case (pft)
      case (3, 4, 6, 8, 9, 10)
         is_tall_arctic_pft = .true.
      case default
         is_tall_arctic_pft = .false.
      end select
   end function is_tall_arctic_pft

  subroutine init_shrub_snow_factors(bounds)
    use decompMod, only : bounds_type
    implicit none
    type(bounds_type), intent(in) :: bounds

    if (.not. allocated(snow_factor_col)) then
       allocate(snow_factor_col(bounds%begc:bounds%endc))
    end if

    snow_factor_col(bounds%begc:bounds%endc) = 1._r8
  end subroutine init_shrub_snow_factors



  subroutine compute_shrub_snow_factors(bounds, snow_factor_col_inout)
    use decompMod,      only : bounds_type
    use ColumnType,     only : col_pp
    use VegetationType, only : veg_pp
    use elm_varctl,     only : shrub_snow_redist_alpha, iulog
    use elm_varpar,     only : maxpatch_pft, natpft_size
    use LandunitType,   only : lun_pp
    implicit none

    type(bounds_type), intent(in) :: bounds
    real(r8), intent(inout) :: snow_factor_col_inout(bounds%begc:bounds%endc)

    integer, parameter :: pft_boreal_shrub = 11
    integer, parameter :: pft_arctic_grass = 12
    real(r8), parameter :: min_wt = 1.0e-12_r8

    integer :: t, c, p
    real(r8) :: f_shrub, f_grass, alpha
    logical :: new_arctic_pfts, tall_col

    snow_factor_col_inout(bounds%begc:bounds%endc) = 1._r8

    if (shrub_snow_redist_alpha < 0._r8) return

    alpha = shrub_snow_redist_alpha
    new_arctic_pfts = (maxpatch_pft == 14 .and. natpft_size == 14)

    do t = bounds%begt, bounds%endt

       f_shrub = 0._r8
       f_grass = 0._r8

       do c = bounds%begc, bounds%endc
          if (.not. col_pp%active(c)) cycle
          if (col_pp%topounit(c) /= t) cycle

          if (new_arctic_pfts) then
            if (.not. col_pp%is_soil(c)) cycle
            if (lun_pp%ispolygon(col_pp%landunit(c))) cycle
            if (col_pp%npfts(c) < 1) cycle
          else
            if (col_pp%npfts(c) /= 1) cycle
          end if

          p = col_pp%pfti(c)

          if (new_arctic_pfts) then
            tall_col = is_tall_arctic_pft(veg_pp%itype(p))
          else
            tall_col = (veg_pp%itype(p) == pft_boreal_shrub)
            if (.not. tall_col .and. veg_pp%itype(p) /= pft_arctic_grass) cycle
          end if

          if (tall_col) then
            f_shrub = f_shrub + col_pp%wttopounit(c)
          else
            f_grass = f_grass + col_pp%wttopounit(c)
          end if
        end do

       if (f_shrub <= min_wt .or. f_grass <= min_wt) cycle

       do c = bounds%begc, bounds%endc
          if (.not. col_pp%active(c)) cycle
          if (col_pp%topounit(c) /= t) cycle
          if (new_arctic_pfts) then
            if (.not. col_pp%is_soil(c)) cycle
            if (lun_pp%ispolygon(col_pp%landunit(c))) cycle
            if (col_pp%npfts(c) < 1) cycle
          else
            if (col_pp%npfts(c) /= 1) cycle
          end if

          p = col_pp%pfti(c)

          if (new_arctic_pfts) then
            tall_col = is_tall_arctic_pft(veg_pp%itype(p))
          else
            tall_col = (veg_pp%itype(p) == pft_boreal_shrub)
            if (.not. tall_col .and. veg_pp%itype(p) /= pft_arctic_grass) cycle
          end if

          if (tall_col) then
            snow_factor_col_inout(c) = 1._r8 + alpha * f_grass / f_shrub
          else
            snow_factor_col_inout(c) = 1._r8 - alpha
          end if
       end do

       if (t == bounds%begt) then
        do c = bounds%begc,bounds%endc
            if (col_pp%active(c) .and. col_pp%topounit(c) == t) then
                write(iulog,*) 'GAM snow_factor: t,c,wttopounit,factor = ', &
                    t, c, col_pp%wttopounit(c), snow_factor_col_inout(c)
            end if
        end do
       end if

    end do

  end subroutine compute_shrub_snow_factors

end module ShrubSnowRedistributeMod