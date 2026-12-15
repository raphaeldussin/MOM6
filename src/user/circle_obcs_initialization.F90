! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Configures the model for the "circle_obcs" experiment which tests
!! Open Boundary Conditions radiating an SSH anomaly.
module circle_obcs_initialization

use MOM_sponge, only : sponge_CS, set_up_sponge_field, initialize_sponge
use MOM_dyn_horgrid, only : dyn_horgrid_type
use MOM_error_handler, only : MOM_mesg, MOM_error, FATAL, is_root_pe
use MOM_file_parser, only : get_param, log_version, param_file_type
use MOM_get_input, only : directories
use MOM_grid, only : ocean_grid_type
use MOM_tracer_registry, only : tracer_registry_type
use MOM_unit_scaling, only : unit_scale_type
use MOM_variables, only : thermo_var_ptrs
use MOM_verticalGrid, only : verticalGrid_type

implicit none ; private

#include <MOM_memory.h>

public circle_obcs_initialize_thickness
public circle_obcs_initialize_temperature_salinity
public circle_obcs_initialize_topography

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".  If the units
! vary with the Boussinesq approximation, the Boussinesq variant is given first.

contains

!> This subroutine initializes layer thicknesses for the circle_obcs experiment.
subroutine circle_obcs_initialize_thickness(h, depth_tot, G, GV, US, param_file, just_read)
  type(ocean_grid_type),   intent(in)  :: G           !< The ocean's grid structure.
  type(verticalGrid_type), intent(in)  :: GV          !< The ocean's vertical grid structure.
  type(unit_scale_type),   intent(in)  :: US          !< A dimensional unit scaling type
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                           intent(out) :: h           !< The thickness that is being initialized [Z ~> m]
  real, dimension(SZI_(G),SZJ_(G)), &
                           intent(in)  :: depth_tot   !< The nominal total depth of the ocean [Z ~> m]
  type(param_file_type),   intent(in)  :: param_file  !< A structure indicating the open file
                                                      !! to parse for model parameter values.
  logical,                 intent(in)  :: just_read   !< If true, this call will only read
                                                      !! parameters without changing h.

  real :: e0(SZK_(GV)+1)   ! The resting interface heights, in depth units [Z ~> m], usually
                           ! negative because it is positive upward.
  real :: eta1D(SZK_(GV)+1)! Interface height relative to the sea surface
                           ! positive upward, in depth units [Z ~> m].
  real :: IC_amp           ! The amplitude of the initial height displacement [Z ~> m].
  real :: diskrad          ! Radius of the elevated disk [km] or [degrees] or [m]
  real :: rad              ! Distance from the center of the elevated disk [km] or [degrees] or [m]
  real :: lonC             ! The x-position of a point [km] or [degrees] or [m]
  real :: latC             ! The y-position of a point [km] or [degrees] or [m]
  real :: xOffset          ! The x-offset of the elevated disc center relative to the domain
                           ! center [km] or [degrees] or [m]
  real :: yOffset          ! The y-offset of the elevated disc center relative to the domain
                           ! center [km] or [degrees] or [m]
  ! This include declares and sets the variable "version".
# include "version_variable.h"
  character(len=40)  :: mdl = "circle_obcs_initialization"   ! This module's name.
  integer :: i, j, k, is, ie, js, je, nz

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec ; nz = GV%ke

  if (.not.just_read) &
    call MOM_mesg("  circle_obcs_initialization.F90, circle_obcs_initialize_thickness: setting thickness", 5)

  if (.not.just_read) call log_version(param_file, mdl, version, "")
  ! Parameters read by cartesian grid initialization
  call get_param(param_file, mdl, "DISK_RADIUS", diskrad, &
                 "The radius of the initially elevated disk in the "//&
                 "circle_obcs test case.", units=G%x_ax_unit_short, &
                 fail_if_missing=.not.just_read, do_not_log=just_read)
  call get_param(param_file, mdl, "DISK_X_OFFSET", xOffset, &
                 "The x-offset of the initially elevated disk in the "//&
                 "circle_obcs test case.", units=G%x_ax_unit_short, &
                 default=0.0, do_not_log=just_read)
  call get_param(param_file, mdl, "DISK_Y_OFFSET", yOffset, &
                 "The y-offset of the initially elevated disk in the "//&
                 "circle_obcs test case.", units=G%y_ax_unit_short, &
                 default=0.0, do_not_log=just_read)
  call get_param(param_file, mdl, "DISK_IC_AMPLITUDE", IC_amp, &
                 "Initial amplitude of interface height displacements "//&
                 "in the circle_obcs test case.", &
                 units='m', default=5.0, scale=US%m_to_Z, do_not_log=just_read)

  if (just_read) return ! All run-time parameters have been read, so return.

  do k=1,nz
    e0(K) = -G%max_depth * real(k-1) / real(nz)
  enddo

  ! Uniform thicknesses for base state
  do j=js,je ; do i=is,ie
    eta1D(nz+1) = -depth_tot(i,j)
    do k=nz,1,-1
      eta1D(K) = e0(K)
      if (eta1D(K) < (eta1D(K+1) + GV%Angstrom_Z)) then
        eta1D(K) = eta1D(K+1) + GV%Angstrom_Z
        h(i,j,k) = GV%Angstrom_Z
      else
        h(i,j,k) = eta1D(K) - eta1D(K+1)
      endif
    enddo
  enddo ; enddo

  ! Perturb base state by circular anomaly in center
  k=nz
  latC = G%south_lat + 0.5*G%len_lat + yOffset
  lonC = G%west_lon + 0.5*G%len_lon + xOffset
  do j=js,je ; do i=is,ie
    rad = sqrt(((G%geoLonT(i,j)-lonC)**2) + ((G%geoLatT(i,j)-latC)**2)) / diskrad
    ! if (rad <= 6.*diskrad) h(i,j,k) = h(i,j,k)+10.0*exp( -0.5*( rad**2 ) )
    rad = min( rad, 1. ) ! Flatten outside radius of diskrad
    rad = rad*(2.*asin(1.)) ! Map 0-1 to 0-pi
    if (nz==1) then
      ! The model is barotropic
      h(i,j,k) = h(i,j,k) + IC_amp * 0.5*(1.+cos(rad)) ! cosine bell
    else
      ! The model is baroclinic
      do k = 1, nz
        h(i,j,k) = h(i,j,k) - 0.5*(1.+cos(rad)) * IC_amp * real( 2*k-nz )
      enddo
    endif
  enddo ; enddo

end subroutine circle_obcs_initialize_thickness

!> Initializes temperature and salinity for the circle_obcs experiment with linear vertical
!! stratification and an optional radial temperature anomaly aligned with the disk.
subroutine circle_obcs_initialize_temperature_salinity(T, S, h, G, GV, US, param_file, just_read)
  type(ocean_grid_type),                     intent(in)  :: G          !< The ocean's grid structure.
  type(verticalGrid_type),                   intent(in)  :: GV         !< The ocean's vertical grid structure.
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(out) :: T          !< Potential temperature [C ~> degC].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(out) :: S          !< Salinity [S ~> ppt].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(in)  :: h          !< Layer thicknesses [Z ~> m].
  type(unit_scale_type),                     intent(in)  :: US         !< A dimensional unit scaling type.
  type(param_file_type),                     intent(in)  :: param_file !< Parameter file handle.
  logical,                                   intent(in)  :: just_read  !< If true, only read parameters.

  ! Local variables
  real :: T_surf    ! Surface reference temperature [C ~> degC]
  real :: T_range   ! Vertical temperature drop from surface to bottom [C ~> degC]
  real :: S_ref     ! Reference uniform salinity [S ~> ppt]
  real :: T_anom    ! Optional radial temperature anomaly amplitude [C ~> degC]
  real :: diskrad   ! Radius of the disk anomaly [km] or [degrees] or [m]
  real :: xOffset   ! x-offset of disk center [km] or [degrees] or [m]
  real :: yOffset   ! y-offset of disk center [km] or [degrees] or [m]
  real :: lonC      ! x-position of disk center [km] or [degrees] or [m]
  real :: latC      ! y-position of disk center [km] or [degrees] or [m]
  real :: rad       ! Normalized radial coordinate mapped to [0, pi] [rad]
  real :: z_top     ! Top depth of current layer (positive downward) [Z ~> m]
  real :: z_mid     ! Mid-depth of current layer (positive downward) [Z ~> m]
  real :: bell      ! Cosine-bell radial shape factor [nondim]
  character(len=40) :: mdl = "circle_obcs_initialization"
  integer :: i, j, k, is, ie, js, je, nz

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec ; nz = GV%ke

  call get_param(param_file, mdl, "CIRCLE_OBCS_T_SURF", T_surf, &
                 "Initial surface temperature in the circle_obcs test case.", &
                 units="degC", default=20.0, scale=US%degC_to_C, do_not_log=just_read)
  call get_param(param_file, mdl, "CIRCLE_OBCS_T_RANGE", T_range, &
                 "Vertical temperature decrease from surface to bottom in circle_obcs.", &
                 units="degC", default=10.0, scale=US%degC_to_C, do_not_log=just_read)
  call get_param(param_file, mdl, "CIRCLE_OBCS_S_REF", S_ref, &
                 "Uniform reference salinity in the circle_obcs test case.", &
                 units="ppt", default=35.0, scale=US%ppt_to_S, do_not_log=just_read)
  call get_param(param_file, mdl, "DISK_T_ANOM", T_anom, &
                 "Amplitude of the initial radial temperature anomaly in circle_obcs.", &
                 units="degC", default=0.0, scale=US%degC_to_C, do_not_log=just_read)
  call get_param(param_file, mdl, "DISK_RADIUS", diskrad, &
                 units=G%x_ax_unit_short, default=24.0, do_not_log=.true.)
  call get_param(param_file, mdl, "DISK_X_OFFSET", xOffset, &
                 units=G%x_ax_unit_short, default=0.0, do_not_log=.true.)
  call get_param(param_file, mdl, "DISK_Y_OFFSET", yOffset, &
                 units=G%y_ax_unit_short, default=0.0, do_not_log=.true.)

  if (just_read) return

  latC = G%south_lat + 0.5*G%len_lat + yOffset
  lonC = G%west_lon + 0.5*G%len_lon + xOffset

  do j=js,je ; do i=is,ie
    rad = sqrt(((G%geoLonT(i,j) - lonC)**2) + ((G%geoLatT(i,j) - latC)**2)) / diskrad
    rad = min(rad, 1.0) * (2.0 * asin(1.0))
    bell = 0.5 * (1.0 + cos(rad))
    z_top = 0.0
    do k=1,nz
      z_mid = z_top + 0.5 * h(i,j,k)
      T(i,j,k) = T_surf - T_range * min(1.0, z_mid / G%max_depth) + T_anom * bell
      S(i,j,k) = S_ref
      z_top = z_top + h(i,j,k)
    enddo
  enddo ; enddo

end subroutine circle_obcs_initialize_temperature_salinity

!> Initializes topography for the circle_obcs experiment, optionally placing a shallow
!! shelf rim around the outer domain edges for testing MASK_OUTSIDE_OBCS and MASKING_DEPTH.
subroutine circle_obcs_initialize_topography(D, G, param_file, max_depth, US)
  type(dyn_horgrid_type),                   intent(in)  :: G          !< Dynamic horizontal grid type.
  real, dimension(G%isd:G%ied,G%jsd:G%jed), intent(out) :: D          !< Ocean bottom depth [Z ~> m].
  type(param_file_type),                    intent(in)  :: param_file !< Parameter file handle.
  real,                                     intent(in)  :: max_depth  !< Maximum ocean depth [Z ~> m].
  type(unit_scale_type),                    intent(in)  :: US         !< A dimensional unit scaling type.

  ! Local variables
  real :: shelf_depth  ! Depth of the optional shallow outer rim [Z ~> m]
  real :: shelf_width  ! Width of the optional shallow outer rim [km] or [degrees] or [m]
  real :: dx_edge      ! Minimum distance to East/West domain edges [km] or [degrees] or [m]
  real :: dy_edge      ! Minimum distance to North/South domain edges [km] or [degrees] or [m]
  character(len=40) :: mdl = "circle_obcs_initialization"
  integer :: i, j

  call get_param(param_file, mdl, "CIRCLE_OBCS_SHELF_WIDTH", shelf_width, &
                 "Width of an optional shallow shelf rim around the outer edges of the "//&
                 "circle_obcs domain. Zero gives a flat bottom.", &
                 units=G%x_ax_unit_short, default=0.0)
  call get_param(param_file, mdl, "CIRCLE_OBCS_SHELF_DEPTH", shelf_depth, &
                 "Depth of the optional shallow outer shelf rim in circle_obcs.", &
                 units="m", default=max_depth*US%Z_to_m, scale=US%m_to_Z)

  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    D(i,j) = max_depth
    if (shelf_width > 0.0) then
      dx_edge = min(G%geoLonT(i,j) - G%west_lon, (G%west_lon + G%len_lon) - G%geoLonT(i,j))
      dy_edge = min(G%geoLatT(i,j) - G%south_lat, (G%south_lat + G%len_lat) - G%geoLatT(i,j))
      if ((dx_edge < shelf_width) .or. (dy_edge < shelf_width)) then
        D(i,j) = shelf_depth
      endif
    endif
  enddo ; enddo

end subroutine circle_obcs_initialize_topography

end module circle_obcs_initialization
