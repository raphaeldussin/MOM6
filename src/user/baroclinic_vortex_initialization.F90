! This file is part of MOM6, the Modular Ocean Model version 6.
! See the LICENSE file for licensing information.
! SPDX-License-Identifier: Apache-2.0

!> Initial conditions for a geostrophically balanced baroclinic mesoscale vortex
!! (Spall & Holland, 1991; Penven et al., 2006; Blayo & Debreu, 2005) embedded in
!! an optional uniform background steering flow to validate oblique open boundary
!! radiation, tangential velocity/gradient conditions, and vorticity handling.
module baroclinic_vortex_initialization

use MOM_error_handler, only : MOM_mesg, MOM_error, FATAL
use MOM_file_parser,   only : get_param, log_version, param_file_type
use MOM_grid,          only : ocean_grid_type
use MOM_unit_scaling,  only : unit_scale_type
use MOM_verticalGrid,  only : verticalGrid_type

implicit none ; private

#include <MOM_memory.h>

character(len=40) :: mdl = "baroclinic_vortex_initialization" !< This module's name.

public baroclinic_vortex_initialize_thickness
public baroclinic_vortex_initialize_temperature_salinity
public baroclinic_vortex_initialize_velocity

! A note on unit descriptions in comments: MOM6 uses units that can be rescaled for dimensional
! consistency testing. These are noted in comments with units like Z, H, L, and T, along with
! their mks counterparts with notation like "a velocity [Z T-1 ~> m s-1]".

contains

!> Initializes layer thicknesses for the baroclinic mesoscale vortex benchmark.
!! The sea surface height combines the compensated warm/cold-core baroclinic pressure
!! anomaly, an optional barotropic SSH anomaly, and a geostrophic background slope
!! supporting the uniform steering flow (VORTEX_U0, VORTEX_V0).
subroutine baroclinic_vortex_initialize_thickness(h, depth_tot, G, GV, US, param_file, just_read)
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
  real :: R_vortex    ! Gaussian e-folding radius of the vortex [L ~> m]
  real :: D_vortex    ! Vertical exponential decay scale of temperature anomaly [Z ~> m]
  real :: dT_amp      ! Peak surface temperature anomaly of vortex (+ warm core) [C ~> degC]
  real :: eta_bt      ! Optional additional barotropic SSH anomaly amplitude [Z ~> m]
  real :: x0, y0      ! Vortex center coordinates in grid axis units [km] or [m]
  real :: U0, V0      ! Uniform background geostrophic steering flow [L T-1 ~> m s-1]
  real :: f0          ! Reference Coriolis parameter [T-1 ~> s-1]
  real :: dRho_dT     ! Linear EOS thermal expansion slope d(rho)/dT [R C-1 ~> kg m-3 degC-1]
  real :: max_depth   ! Maximum ocean depth [Z ~> m]
  real :: dx, dy      ! Displacements from vortex center [L ~> m]
  real :: phi         ! Horizontal Gaussian structure exp(-r^2 / (2 R^2)) [nondim]
  real :: eta_bc      ! Bottom-compensated baroclinic SSH amplitude [Z ~> m]
  real :: eta         ! Total initial sea surface height anomaly [Z ~> m]
  real :: h_col       ! Total water column thickness [Z ~> m]
  real :: I_nz        ! Inverse number of vertical layers [nondim]
  integer :: i, j, k, is, ie, js, je, nz
  ! This include declares and sets the variable "version".
# include "version_variable.h"

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec ; nz = GV%ke

  if (.not. just_read) then
    call MOM_mesg("  baroclinic_vortex_initialization: setting thickness", 5)
    call log_version(param_file, mdl, version, "")
  endif

  call get_param(param_file, mdl, "VORTEX_RADIUS", R_vortex, &
                 "Gaussian radius of the baroclinic mesoscale vortex.", &
                 units="km", default=50.0, scale=1.0e3*US%m_to_L, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_DEPTH_SCALE", D_vortex, &
                 "Vertical exponential decay scale of the vortex temperature anomaly.", &
                 units="m", default=300.0, scale=US%m_to_Z, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_DT_AMP", dT_amp, &
                 "Peak surface temperature anomaly of the vortex (positive for warm-core).", &
                 units="degC", default=3.0, scale=US%degC_to_C, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_BT_SSH_AMP", eta_bt, &
                 "Additional barotropic SSH anomaly amplitude of the vortex.", &
                 units="m", default=0.0, scale=US%m_to_Z, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_X0", x0, &
                 "Initial x-coordinate of the vortex center in grid axis units.", &
                 units=G%x_ax_unit_short, default=G%west_lon+0.5*G%len_lon, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_Y0", y0, &
                 "Initial y-coordinate of the vortex center in grid axis units.", &
                 units=G%y_ax_unit_short, default=G%south_lat+0.5*G%len_lat, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_U0", U0, &
                 "Uniform zonal background steering velocity.", &
                 units="m s-1", default=0.0, scale=US%m_s_to_L_T, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_V0", V0, &
                 "Uniform meridional background steering velocity.", &
                 units="m s-1", default=0.0, scale=US%m_s_to_L_T, do_not_log=just_read)
  call get_param(param_file, mdl, "F_0", f0, &
                 units="s-1", default=1.0e-4, scale=US%T_to_s, do_not_log=.true.)
  call get_param(param_file, mdl, "DRHO_DT", dRho_dT, &
                 units="kg m-3 degC-1", default=-0.2, &
                 scale=US%kg_m3_to_R*US%C_to_degC, do_not_log=.true.)
  call get_param(param_file, mdl, "MAXIMUM_DEPTH", max_depth, &
                 units="m", default=1000.0, scale=US%m_to_Z, do_not_log=.true.)

  if (just_read) return

  if (G%grid_unit_to_L <= 0.0) call MOM_error(FATAL, "baroclinic_vortex_initialization: "//&
      "baroclinic_vortex_initialize_thickness requires Cartesian axis units.")
  if (R_vortex <= 0.0) call MOM_error(FATAL, "baroclinic_vortex_initialization: "//&
      "VORTEX_RADIUS must be positive.")
  if (D_vortex <= 0.0) call MOM_error(FATAL, "baroclinic_vortex_initialization: "//&
      "VORTEX_DEPTH_SCALE must be positive.")

  ! Baroclinic SSH amplitude chosen so the bottom pressure anomaly at z = -max_depth vanishes.
  eta_bc = -(dRho_dT / GV%Rho0) * dT_amp * D_vortex * (1.0 - exp(-max_depth / D_vortex))
  I_nz = 1.0 / real(nz)

  do j=js,je ; do i=is,ie
    dx = (G%geoLonT(i,j) - x0) * G%grid_unit_to_L
    dy = (G%geoLatT(i,j) - y0) * G%grid_unit_to_L
    phi = exp(-0.5 * ((dx*dx) + (dy*dy)) / (R_vortex*R_vortex))
    eta = ((eta_bt + eta_bc) * phi) + ((f0 / GV%g_Earth) * ((V0 * dx) - (U0 * dy)))
    h_col = max(depth_tot(i,j) + eta, real(nz) * GV%Angstrom_Z)
    do k=1,nz
      h(i,j,k) = h_col * I_nz
    enddo
  enddo ; enddo

end subroutine baroclinic_vortex_initialize_thickness

!> Initializes temperature and salinity for the baroclinic mesoscale vortex benchmark.
subroutine baroclinic_vortex_initialize_temperature_salinity(T, S, h, G, GV, US, param_file, just_read)
  type(ocean_grid_type),                     intent(in)  :: G          !< Ocean grid structure.
  type(verticalGrid_type),                   intent(in)  :: GV         !< Vertical grid structure.
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(out) :: T          !< Potential temperature [C ~> degC].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(out) :: S          !< Salinity [S ~> ppt].
  real, dimension(SZI_(G),SZJ_(G),SZK_(GV)), intent(in)  :: h          !< Layer thickness [Z ~> m].
  type(unit_scale_type),                     intent(in)  :: US         !< A dimensional unit scaling type.
  type(param_file_type),                     intent(in)  :: param_file !< Parameter file handle.
  logical,                                   intent(in)  :: just_read  !< If true, only read parameters.

  ! Local variables
  real :: R_vortex    ! Gaussian radius of the vortex [L ~> m]
  real :: D_vortex    ! Vertical exponential decay scale [Z ~> m]
  real :: dT_amp      ! Peak surface temperature anomaly [C ~> degC]
  real :: T_surf      ! Background surface temperature [C ~> degC]
  real :: T_range     ! Background vertical temperature drop [C ~> degC]
  real :: S_ref       ! Background uniform salinity [S ~> ppt]
  real :: x0, y0      ! Vortex center coordinates in grid axis units [km] or [m]
  real :: max_depth   ! Maximum ocean depth [Z ~> m]
  real :: dx, dy      ! Displacements from vortex center [L ~> m]
  real :: phi         ! Horizontal Gaussian structure [nondim]
  real :: d_top       ! Top depth of layer k (positive downward from surface) [Z ~> m]
  real :: d_bot       ! Bottom depth of layer k [Z ~> m]
  real :: d_mid       ! Mid-depth of layer k [Z ~> m]
  real :: vert_avg    ! Layer-averaged vertical decay factor [nondim]
  integer :: i, j, k, is, ie, js, je, nz

  is = G%isc ; ie = G%iec ; js = G%jsc ; je = G%jec ; nz = GV%ke

  call get_param(param_file, mdl, "VORTEX_T_SURF", T_surf, &
                 "Background surface potential temperature in baroclinic_vortex.", &
                 units="degC", default=20.0, scale=US%degC_to_C, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_T_RANGE", T_range, &
                 "Background vertical temperature decrease over MAXIMUM_DEPTH.", &
                 units="degC", default=10.0, scale=US%degC_to_C, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_S_REF", S_ref, &
                 "Uniform reference salinity in baroclinic_vortex.", &
                 units="ppt", default=35.0, scale=US%ppt_to_S, do_not_log=just_read)
  call get_param(param_file, mdl, "VORTEX_RADIUS", R_vortex, &
                 units="km", default=50.0, scale=1.0e3*US%m_to_L, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_DEPTH_SCALE", D_vortex, &
                 units="m", default=300.0, scale=US%m_to_Z, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_DT_AMP", dT_amp, &
                 units="degC", default=3.0, scale=US%degC_to_C, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_X0", x0, &
                 units=G%x_ax_unit_short, default=G%west_lon+0.5*G%len_lon, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_Y0", y0, &
                 units=G%y_ax_unit_short, default=G%south_lat+0.5*G%len_lat, do_not_log=.true.)
  call get_param(param_file, mdl, "MAXIMUM_DEPTH", max_depth, &
                 units="m", default=1000.0, scale=US%m_to_Z, do_not_log=.true.)

  if (just_read) return

  do j=js,je ; do i=is,ie
    dx = (G%geoLonT(i,j) - x0) * G%grid_unit_to_L
    dy = (G%geoLatT(i,j) - y0) * G%grid_unit_to_L
    phi = exp(-0.5 * ((dx*dx) + (dy*dy)) / (R_vortex*R_vortex))
    d_top = 0.0
    do k=1,nz
      d_bot = d_top + h(i,j,k)
      d_mid = 0.5 * (d_top + d_bot)
      if (h(i,j,k) > GV%Angstrom_Z) then
        vert_avg = (D_vortex / h(i,j,k)) * (exp(-d_top / D_vortex) - exp(-d_bot / D_vortex))
      else
        vert_avg = exp(-d_mid / D_vortex)
      endif
      T(i,j,k) = (T_surf - T_range * min(1.0, d_mid / max_depth)) + (dT_amp * phi * vert_avg)
      S(i,j,k) = S_ref
      d_top = d_bot
    enddo
  enddo ; enddo

end subroutine baroclinic_vortex_initialize_temperature_salinity

!> Initializes geostrophically balanced 3-D velocities for the baroclinic mesoscale vortex.
subroutine baroclinic_vortex_initialize_velocity(u, v, G, GV, US, param_file, just_read)
  type(ocean_grid_type),                      intent(in)  :: G          !< Ocean grid structure.
  type(verticalGrid_type),                    intent(in)  :: GV         !< Vertical grid structure.
  real, dimension(SZIB_(G),SZJ_(G),SZK_(GV)), intent(out) :: u          !< Zonal velocity [L T-1 ~> m s-1].
  real, dimension(SZI_(G),SZJB_(G),SZK_(GV)), intent(out) :: v          !< Meridional velocity [L T-1 ~> m s-1].
  type(unit_scale_type),                      intent(in)  :: US         !< A dimensional unit scaling type.
  type(param_file_type),                      intent(in)  :: param_file !< Parameter file handle.
  logical,                                    intent(in)  :: just_read  !< If true, only read parameters.

  ! Local variables
  real :: R_vortex    ! Gaussian radius of the vortex [L ~> m]
  real :: D_vortex    ! Vertical exponential decay scale [Z ~> m]
  real :: dT_amp      ! Peak surface temperature anomaly [C ~> degC]
  real :: eta_bt      ! Additional barotropic SSH anomaly amplitude [Z ~> m]
  real :: x0, y0      ! Vortex center coordinates in grid axis units [km] or [m]
  real :: U0, V0      ! Uniform background geostrophic steering velocity [L T-1 ~> m s-1]
  real :: f0          ! Reference Coriolis parameter [T-1 ~> s-1]
  real :: dRho_dT     ! Linear EOS thermal expansion slope d(rho)/dT [R C-1 ~> kg m-3 degC-1]
  real :: max_depth   ! Maximum ocean depth [Z ~> m]
  real :: dx, dy      ! Displacements from vortex center [L ~> m]
  real :: phi         ! Horizontal Gaussian structure [nondim]
  real :: d_mid       ! Resting mid-depth of layer k [Z ~> m]
  real :: exp_bot     ! Bottom decay factor exp(-max_depth / D_vortex) [nondim]
  real :: psi_amp     ! Depth-dependent geopotential amplitude A(z) [L2 T-2 ~> m2 s-2]
  real :: fac_vel     ! Geostrophic swirl factor A(z) / (f0 * R^2) [T-1 ~> s-1]
  integer :: i, j, k, nz

  nz = GV%ke

  call get_param(param_file, mdl, "VORTEX_RADIUS", R_vortex, &
                 units="km", default=50.0, scale=1.0e3*US%m_to_L, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_DEPTH_SCALE", D_vortex, &
                 units="m", default=300.0, scale=US%m_to_Z, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_DT_AMP", dT_amp, &
                 units="degC", default=3.0, scale=US%degC_to_C, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_BT_SSH_AMP", eta_bt, &
                 units="m", default=0.0, scale=US%m_to_Z, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_X0", x0, &
                 units=G%x_ax_unit_short, default=G%west_lon+0.5*G%len_lon, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_Y0", y0, &
                 units=G%y_ax_unit_short, default=G%south_lat+0.5*G%len_lat, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_U0", U0, &
                 units="m s-1", default=0.0, scale=US%m_s_to_L_T, do_not_log=.true.)
  call get_param(param_file, mdl, "VORTEX_V0", V0, &
                 units="m s-1", default=0.0, scale=US%m_s_to_L_T, do_not_log=.true.)
  call get_param(param_file, mdl, "F_0", f0, &
                 units="s-1", default=1.0e-4, scale=US%T_to_s, do_not_log=.true.)
  call get_param(param_file, mdl, "DRHO_DT", dRho_dT, &
                 units="kg m-3 degC-1", default=-0.2, &
                 scale=US%kg_m3_to_R*US%C_to_degC, do_not_log=.true.)
  call get_param(param_file, mdl, "MAXIMUM_DEPTH", max_depth, &
                 units="m", default=1000.0, scale=US%m_to_Z, do_not_log=.true.)

  if (just_read) return

  if (abs(f0) <= 0.0) call MOM_error(FATAL, "baroclinic_vortex_initialization: "//&
      "F_0 must be non-zero for geostrophic vortex initialization.")

  u(:,:,:) = 0.0
  v(:,:,:) = 0.0
  exp_bot = exp(-max_depth / D_vortex)

  do k=1,nz
    d_mid = ((real(k) - 0.5) / real(nz)) * max_depth
    psi_amp = GV%g_Earth * (eta_bt - (dRho_dT / GV%Rho0) * dT_amp * D_vortex * &
              (exp(-d_mid / D_vortex) - exp_bot))
    fac_vel = psi_amp / (f0 * (R_vortex * R_vortex))

    do j=G%jsc,G%jec ; do I=G%IscB,G%IecB
      dx = (G%geoLonCu(I,j) - x0) * G%grid_unit_to_L
      dy = (G%geoLatCu(I,j) - y0) * G%grid_unit_to_L
      phi = exp(-0.5 * ((dx*dx) + (dy*dy)) / (R_vortex*R_vortex))
      u(I,j,k) = (U0 + ((fac_vel * dy) * phi)) * G%mask2dCu(I,j)
    enddo ; enddo

    do J=G%JscB,G%JecB ; do i=G%isc,G%iec
      dx = (G%geoLonCv(i,J) - x0) * G%grid_unit_to_L
      dy = (G%geoLatCv(i,J) - y0) * G%grid_unit_to_L
      phi = exp(-0.5 * ((dx*dx) + (dy*dy)) / (R_vortex*R_vortex))
      v(i,J,k) = (V0 - ((fac_vel * dx) * phi)) * G%mask2dCv(i,J)
    enddo ; enddo
  enddo

end subroutine baroclinic_vortex_initialize_velocity

end module baroclinic_vortex_initialization
