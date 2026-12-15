! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Initial conditions for a sloping-shelf baroclinic coastal jet in analytical
!! thermal-wind balance (Chapman, 1985; Palma & Matano, 1998, 2000; Marchesiello
!! et al., 2001) to validate cross-shelf open boundary conditions, coastal
!! vorticity-node vertical remapping, MASKING_DEPTH, and tangential shear/strain.
module coastal_jet_obc_initialization

use MOM_dyn_horgrid,   only : dyn_horgrid_type
use MOM_error_handler, only : MOM_mesg, MOM_error, FATAL
use MOM_file_parser,   only : get_param, log_version, param_file_type
use MOM_grid,          only : ocean_grid_type
use MOM_unit_scaling,  only : unit_scale_type
use MOM_verticalGrid,  only : verticalGrid_type

implicit none ; private

#include <MOM_memory.h>

character(len=40) :: mdl = "coastal_jet_obc_initialization" !< This module's name.

public coastal_jet_initialize_topography
public coastal_jet_initialize_thickness
public coastal_jet_initialize_temperature_salinity
public coastal_jet_initialize_velocity

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".

contains

!> Initializes continental-shelf topography for the coastal_jet OBC benchmark:
!! a shallow coastal strip along the southern edge (y < wall_width) transitioning
!! to a linearly sloping shelf down to max_depth.
subroutine coastal_jet_initialize_topography(D, G, param_file, max_depth, US)
  type(dyn_horgrid_type),                   intent(in)  :: G          !< Dynamic horizontal grid type.
  real, dimension(G%isd:G%ied,G%jsd:G%jed), intent(out) :: D          !< Ocean bottom depth [Z ~> m].
  type(param_file_type),                    intent(in)  :: param_file !< Parameter file handle.
  real,                                     intent(in)  :: max_depth  !< Maximum ocean depth [Z ~> m].
  type(unit_scale_type),                    intent(in)  :: US         !< A dimensional unit scaling type.

  ! Local variables
  real :: wall_width   ! Width of the southern coastal land/shallow strip [L ~> m]
  real :: land_depth   ! Depth on the southern coastal strip (<= MASKING_DEPTH) [Z ~> m]
  real :: shelf_depth  ! Water depth immediately offshore of the coastline [Z ~> m]
  real :: shelf_slope  ! Bottom slope offshore of the coastline [Z L-1 ~> nondim]
  real :: y_off        ! Cross-shelf distance from south_lat [L ~> m]
  integer :: i, j
  ! This include declares and sets the variable "version".
# include "version_variable.h"

  call log_version(param_file, mdl, version, "")
  call get_param(param_file, mdl, "COASTAL_JET_WALL_WIDTH", wall_width, &
                 "Width of the southern coastal land strip in coastal_jet.", &
                 units="km", default=20.0, scale=1.0e3*US%m_to_L)
  call get_param(param_file, mdl, "COASTAL_JET_LAND_DEPTH", land_depth, &
                 "Bottom depth assigned to the southern coastal strip (set <= MASKING_DEPTH).", &
                 units="m", default=0.0, scale=US%m_to_Z)
  call get_param(param_file, mdl, "COASTAL_JET_SHELF_DEPTH", shelf_depth, &
                 "Bottom depth immediately offshore of the coastal strip.", &
                 units="m", default=50.0, scale=US%m_to_Z)
  call get_param(param_file, mdl, "COASTAL_JET_SLOPE", shelf_slope, &
                 "Cross-shelf bottom slope offshore of the coastal strip.", &
                 units="nondim", default=0.005, scale=US%L_to_Z)

  if (G%grid_unit_to_L <= 0.0) call MOM_error(FATAL, "coastal_jet_obc_initialization: "//&
      "coastal_jet_initialize_topography requires Cartesian axis units.")

  do j=G%jsc,G%jec ; do i=G%isc,G%iec
    y_off = (G%geoLatT(i,j) - G%south_lat) * G%grid_unit_to_L
    if (y_off < wall_width) then
      D(i,j) = land_depth
    else
      D(i,j) = min(max_depth, shelf_depth + (shelf_slope * (y_off - wall_width)))
    endif
  enddo ; enddo

end subroutine coastal_jet_initialize_topography

!> Initializes layer thicknesses with the geostrophic sea surface height of a
!! Bickley coastal jet u(y,d) = U_jet * sech^2((y - y_j) / W_j) * exp(-d / D_j)
!! plus an optional localized transient SSH pulse.
subroutine coastal_jet_initialize_thickness(h, depth_tot, G, GV, US, param_file, just_read)
  type(ocean_grid_type),   intent(in)  :: G          !< The ocean's grid structure.
  type(verticalGrid_type), intent(in)  :: GV         !< The ocean's vertical grid structure.
  type(unit_scale_type),   intent(in)  :: US         !< A dimensional unit scaling type.
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), &
                           intent(out) :: h          !< Initial layer thicknesses [Z ~> m].
  real, dimension(SZI_(G),SZJ_(G)), &
                           intent(in)  :: depth_tot  !< Nominal total ocean depth [Z ~> m].
  type(param_file_type),   intent(in)  :: param_file !< Parameter file handle.
  logical,                 intent(in)  :: just_read  !< If true, only read parameters.

  ! Local variables
  real :: U_jet        ! Peak surface alongshore jet velocity [L T-1 ~> m s-1]
  real :: W_jet        ! Cross-shelf half-width of the Bickley jet [L ~> m]
  real :: y_jet        ! Cross-shelf center of the jet from south_lat [L ~> m]
  real :: pulse_amp    ! Amplitude of optional transient Gaussian SSH pulse [Z ~> m]
  real :: pulse_x0     ! Zonal center of optional transient pulse [L ~> m]
  real :: f0           ! Reference Coriolis parameter [T-1 ~> s-1]
  real :: x_off, y_off ! Coordinates relative to (west_lon, south_lat) [L ~> m]
  real :: xi           ! Normalized cross-shelf coordinate (y - y_j) / W_j [nondim]
  real :: dx_p, dy_p   ! Displacements from optional pulse center [L ~> m]
  real :: eta          ! Total initial sea surface height anomaly [Z ~> m]
  real :: h_col        ! Total water column thickness [Z ~> m]
  real :: I_nz         ! Inverse number of vertical layers [nondim]
  integer :: i, j, k, is, ie, js, je, nz
  ! This include declares and sets the variable "version".
# include "version_variable.h"

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec ; nz = GV%ke

  if (.not. just_read) then
    call MOM_mesg("  coastal_jet_obc_initialization: setting thickness", 5)
    call log_version(param_file, mdl, version, "")
  endif

  call get_param(param_file, mdl, "COASTAL_JET_VEL", U_jet, &
                 "Peak surface alongshore velocity of the coastal Bickley jet.", &
                 units="m s-1", default=0.5, scale=US%m_s_to_L_T, do_not_log=just_read)
  call get_param(param_file, mdl, "COASTAL_JET_WIDTH", W_jet, &
                 "Cross-shelf half-width scale of the coastal Bickley jet.", &
                 units="km", default=30.0, scale=1.0e3*US%m_to_L, do_not_log=just_read)
  call get_param(param_file, mdl, "COASTAL_JET_Y0", y_jet, &
                 "Cross-shelf distance of the jet core north of SOUTHLAT.", &
                 units="km", default=0.5*G%len_lat*G%grid_unit_to_L*US%L_to_m*1.0e-3, &
                 scale=1.0e3*US%m_to_L, do_not_log=just_read)
  call get_param(param_file, mdl, "COASTAL_JET_PULSE_AMP", pulse_amp, &
                 "Amplitude of an optional localized Gaussian SSH perturbation on the jet.", &
                 units="m", default=0.0, scale=US%m_to_Z, do_not_log=just_read)
  call get_param(param_file, mdl, "COASTAL_JET_PULSE_X0", pulse_x0, &
                 "Alongshore distance of the optional SSH pulse east of WESTLON.", &
                 units="km", default=0.35*G%len_lon*G%grid_unit_to_L*US%L_to_m*1.0e-3, &
                 scale=1.0e3*US%m_to_L, do_not_log=just_read)
  call get_param(param_file, mdl, "F_0", f0, &
                 units="s-1", default=1.0e-4, scale=US%T_to_s, do_not_log=.true.)

  if (just_read) return

  if (G%grid_unit_to_L <= 0.0) call MOM_error(FATAL, "coastal_jet_obc_initialization: "//&
      "coastal_jet_initialize_thickness requires Cartesian axis units.")
  if (W_jet <= 0.0) call MOM_error(FATAL, "coastal_jet_obc_initialization: "//&
      "COASTAL_JET_WIDTH must be positive.")

  I_nz = 1.0 / real(nz)

  do j=js,je ; do i=is,ie
    x_off = (G%geoLonT(i,j) - G%west_lon) * G%grid_unit_to_L
    y_off = (G%geoLatT(i,j) - G%south_lat) * G%grid_unit_to_L
    xi = (y_off - y_jet) / W_jet
    eta = -((f0 * U_jet) * W_jet / GV%g_Earth) * tanh(xi)
    if (pulse_amp /= 0.0) then
      dx_p = x_off - pulse_x0
      dy_p = y_off - y_jet
      eta = eta + (pulse_amp * exp(-0.5 * ((dx_p*dx_p) + (dy_p*dy_p)) / (W_jet*W_jet)))
    endif
    h_col = max(depth_tot(i,j) + eta, real(nz) * GV%Angstrom_Z)
    do k=1,nz
      h(i,j,k) = h_col * I_nz
    enddo
  enddo ; enddo

end subroutine coastal_jet_initialize_thickness

!> Initializes temperature and salinity in exact thermal-wind balance with the
!! baroclinic coastal Bickley jet (for linear EOS with slope DRHO_DT).
subroutine coastal_jet_initialize_temperature_salinity(T, S, h, G, GV, US, param_file, just_read)
  type(ocean_grid_type),                     intent(in)  :: G          !< Ocean grid structure.
  type(verticalGrid_type),                   intent(in)  :: GV         !< Vertical grid structure.
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(out) :: T          !< Potential temperature [C ~> degC].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(out) :: S          !< Salinity [S ~> ppt].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(in)  :: h          !< Layer thickness [Z ~> m].
  type(unit_scale_type),                     intent(in)  :: US         !< A dimensional unit scaling type.
  type(param_file_type),                     intent(in)  :: param_file !< Parameter file handle.
  logical,                                   intent(in)  :: just_read  !< If true, only read parameters.

  ! Local variables
  real :: U_jet      ! Peak surface alongshore jet velocity [L T-1 ~> m s-1]
  real :: W_jet      ! Cross-shelf half-width of the jet [L ~> m]
  real :: y_jet      ! Cross-shelf center of the jet from south_lat [L ~> m]
  real :: D_jet      ! Vertical exponential decay scale of the jet [Z ~> m]
  real :: T_surf     ! Background surface potential temperature [C ~> degC]
  real :: T_range    ! Background vertical temperature decrease [C ~> degC]
  real :: S_ref      ! Uniform reference salinity [S ~> ppt]
  real :: f0         ! Reference Coriolis parameter [T-1 ~> s-1]
  real :: dRho_dT    ! Linear EOS thermal expansion slope d(rho)/dT [R C-1 ~> kg m-3 degC-1]
  real :: max_depth  ! Maximum ocean depth [Z ~> m]
  real :: T_amp      ! Thermal-wind temperature contrast amplitude [C ~> degC]
  real :: y_off      ! Cross-shelf distance from south_lat [L ~> m]
  real :: tanh_xi    ! Cross-shelf profile tanh((y - y_j) / W_j) [nondim]
  real :: d_top      ! Top depth of layer k [Z ~> m]
  real :: d_bot      ! Bottom depth of layer k [Z ~> m]
  real :: d_mid      ! Mid-depth of layer k [Z ~> m]
  real :: vert_avg   ! Layer-averaged vertical decay factor [nondim]
  integer :: i, j, k, is, ie, js, je, nz

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec ; nz = GV%ke

  call get_param(param_file, mdl, "COASTAL_JET_DEPTH_SCALE", D_jet, &
                 "Vertical exponential decay scale of the baroclinic coastal jet.", &
                 units="m", default=250.0, scale=US%m_to_Z, do_not_log=just_read)
  call get_param(param_file, mdl, "COASTAL_JET_T_SURF", T_surf, &
                 "Background surface potential temperature in coastal_jet.", &
                 units="degC", default=20.0, scale=US%degC_to_C, do_not_log=just_read)
  call get_param(param_file, mdl, "COASTAL_JET_T_RANGE", T_range, &
                 "Background vertical temperature decrease over MAXIMUM_DEPTH.", &
                 units="degC", default=10.0, scale=US%degC_to_C, do_not_log=just_read)
  call get_param(param_file, mdl, "COASTAL_JET_S_REF", S_ref, &
                 "Uniform reference salinity in coastal_jet.", &
                 units="ppt", default=35.0, scale=US%ppt_to_S, do_not_log=just_read)
  call get_param(param_file, mdl, "COASTAL_JET_VEL", U_jet, &
                 units="m s-1", default=0.5, scale=US%m_s_to_L_T, do_not_log=.true.)
  call get_param(param_file, mdl, "COASTAL_JET_WIDTH", W_jet, &
                 units="km", default=30.0, scale=1.0e3*US%m_to_L, do_not_log=.true.)
  call get_param(param_file, mdl, "COASTAL_JET_Y0", y_jet, &
                 units="km", default=0.5*G%len_lat*G%grid_unit_to_L*US%L_to_m*1.0e-3, &
                 scale=1.0e3*US%m_to_L, do_not_log=.true.)
  call get_param(param_file, mdl, "F_0", f0, &
                 units="s-1", default=1.0e-4, scale=US%T_to_s, do_not_log=.true.)
  call get_param(param_file, mdl, "DRHO_DT", dRho_dT, &
                 units="kg m-3 degC-1", default=-0.2, &
                 scale=US%kg_m3_to_R*US%C_to_degC, do_not_log=.true.)
  call get_param(param_file, mdl, "MAXIMUM_DEPTH", max_depth, &
                 units="m", default=1000.0, scale=US%m_to_Z, do_not_log=.true.)

  if (just_read) return

  if (D_jet <= 0.0) call MOM_error(FATAL, "coastal_jet_obc_initialization: "//&
      "COASTAL_JET_DEPTH_SCALE must be positive.")
  if (abs(dRho_dT) <= 0.0) call MOM_error(FATAL, "coastal_jet_obc_initialization: "//&
      "DRHO_DT must be non-zero for thermal-wind coastal jet initialization.")

  T_amp = ((GV%Rho0 * f0) * (U_jet * W_jet)) / ((GV%g_Earth * dRho_dT) * D_jet)

  do j=js,je ; do i=is,ie
    y_off = (G%geoLatT(i,j) - G%south_lat) * G%grid_unit_to_L
    tanh_xi = tanh((y_off - y_jet) / W_jet)
    d_top = 0.0
    do k=1,nz
      d_bot = d_top + h(i,j,k)
      d_mid = 0.5 * (d_top + d_bot)
      if (h(i,j,k) > GV%Angstrom_Z) then
        vert_avg = (D_jet / h(i,j,k)) * (exp(-d_top / D_jet) - exp(-d_bot / D_jet))
      else
        vert_avg = exp(-d_mid / D_jet)
      endif
      T(i,j,k) = (T_surf - T_range * min(1.0, d_mid / max_depth)) + ((T_amp * tanh_xi) * vert_avg)
      S(i,j,k) = S_ref
      d_top = d_bot
    enddo
  enddo ; enddo

end subroutine coastal_jet_initialize_temperature_salinity

!> Initializes 3-D velocity for the baroclinic coastal Bickley jet using layer-averaged
!! depths from h so velocity matches the thermal-wind buoyancy field over sloping topography.
subroutine coastal_jet_initialize_velocity(u, v, h, G, GV, US, param_file, just_read)
  type(ocean_grid_type),                      intent(in)  :: G          !< Ocean grid structure.
  type(verticalGrid_type),                    intent(in)  :: GV         !< Vertical grid structure.
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)), intent(out) :: u          !< Zonal velocity [L T-1 ~> m s-1].
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)), intent(out) :: v          !< Meridional velocity [L T-1 ~> m s-1].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)),  intent(in)  :: h          !< Layer thickness [H ~> m or kg m-2].
  type(unit_scale_type),                      intent(in)  :: US         !< A dimensional unit scaling type.
  type(param_file_type),                      intent(in)  :: param_file !< Parameter file handle.
  logical,                                    intent(in)  :: just_read  !< If true, only read parameters.

  ! Local variables
  real :: U_jet      ! Peak surface alongshore jet velocity [L T-1 ~> m s-1]
  real :: W_jet      ! Cross-shelf half-width of the jet [L ~> m]
  real :: y_jet      ! Cross-shelf center of the jet from south_lat [L ~> m]
  real :: D_jet      ! Vertical exponential decay scale of the jet [Z ~> m]
  real :: y_off      ! Cross-shelf distance from south_lat [L ~> m]
  real :: xi         ! Normalized cross-shelf coordinate (y - y_j) / W_j [nondim]
  real :: sech2_xi   ! Cross-shelf jet profile sech^2(xi) [nondim]
  real :: h_face     ! Layer thickness at u-face [Z ~> m]
  real :: d_top      ! Top depth of layer k at u-face [Z ~> m]
  real :: d_bot      ! Bottom depth of layer k at u-face [Z ~> m]
  real :: d_mid      ! Mid-depth of layer k at u-face [Z ~> m]
  real :: vert_avg   ! Layer-averaged vertical decay factor [nondim]
  integer :: i, j, k, nz

  nz = GV%ke

  call get_param(param_file, mdl, "COASTAL_JET_VEL", U_jet, &
                 units="m s-1", default=0.5, scale=US%m_s_to_L_T, do_not_log=.true.)
  call get_param(param_file, mdl, "COASTAL_JET_WIDTH", W_jet, &
                 units="km", default=30.0, scale=1.0e3*US%m_to_L, do_not_log=.true.)
  call get_param(param_file, mdl, "COASTAL_JET_Y0", y_jet, &
                 units="km", default=0.5*G%len_lat*G%grid_unit_to_L*US%L_to_m*1.0e-3, &
                 scale=1.0e3*US%m_to_L, do_not_log=.true.)
  call get_param(param_file, mdl, "COASTAL_JET_DEPTH_SCALE", D_jet, &
                 units="m", default=250.0, scale=US%m_to_Z, do_not_log=.true.)

  if (just_read) return

  u(:,:,:) = 0.0
  v(:,:,:) = 0.0

  do j=G%jsc,G%jec ; do I=G%IscB,G%IecB
    if (G%mask2dCu(I,j) <= 0.0) cycle
    y_off = (G%geoLatCu(I,j) - G%south_lat) * G%grid_unit_to_L
    xi = (y_off - y_jet) / W_jet
    sech2_xi = 1.0 / (cosh(xi) * cosh(xi))
    d_top = 0.0
    do k=1,nz
      if ((G%mask2dT(i,j) > 0.0) .and. (G%mask2dT(i+1,j) > 0.0)) then
        h_face = 0.5 * (h(i,j,k) + h(i+1,j,k)) * GV%H_to_Z
      elseif (G%mask2dT(i,j) > 0.0) then
        h_face = h(i,j,k) * GV%H_to_Z
      else
        h_face = h(i+1,j,k) * GV%H_to_Z
      endif
      d_bot = d_top + h_face
      d_mid = 0.5 * (d_top + d_bot)
      if (h_face > GV%Angstrom_Z) then
        vert_avg = (D_jet / h_face) * (exp(-d_top / D_jet) - exp(-d_bot / D_jet))
      else
        vert_avg = exp(-d_mid / D_jet)
      endif
      u(I,j,k) = ((U_jet * sech2_xi) * vert_avg) * G%mask2dCu(I,j)
      d_top = d_bot
    enddo
  enddo ; enddo

end subroutine coastal_jet_initialize_velocity

end module coastal_jet_obc_initialization
