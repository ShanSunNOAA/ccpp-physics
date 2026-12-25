!>\file skinsst.f90
!! This file contains Rainer's skin temperature scheme.

module state_eqn
  implicit none
  ! --- coefficients for sigma-0 (based on Brydon & Sun fit, JGR 1999)
  real, parameter, dimension(7) :: coef = (/ &
       -1.36471E-01,  4.68181E-02,  8.07004E-01, -7.45353E-03, -2.94418E-03, &
        3.43570E-05,  3.48658E-05 /)
contains

   real function sig(t,s)
! --- sea water density (sigma = density - 1000) at p=0
   real, intent(in) :: t, s
!  sig = coef(1)+s*coef(3)+				&
!     t*(coef(2)+s*coef(5)+				&
!     t*(coef(4)+s*coef(7)+t*coef(6)))
   sig = t*(t*(s*coef(7)+t*coef(6)+coef(4))		& ! alt.grouping
              +s*coef(5)          +coef(2))		&
              +s*coef(3)          +coef(1)
   return
   end function sig

   real function dsigdt(t,s)
! --- thermal expansion coefficient
   real, intent(in) :: t, s
!  dsigdt = coef(2)+s*coef(5)+2.*t*(coef(4)+s*coef(7)+1.5*t*coef(6))
   dsigdt = 2.*t*(1.5*t*coef(6)+s*coef(7)+coef(4))+s*coef(5)+coef(2) ! alt.grouping
   return
   end function dsigdt

   real function dsigds(t,s)
! --- saline contraction coefficient
   real, intent(in) :: t, s
!  dsigds = coef(3)+t*(coef(5)+t*coef(7))
   dsigds = t*(t*coef(7)+coef(5))+coef(3)		 ! alt.grouping
   return
   end function dsigds
end module state_eqn


module skinsst
  use machine,                 only : kind_phys
  use state_eqn
  use funcphys,                only : fpvs
  use module_nst_parameters,   only : kw => tc_w, visw, cp_w, z_c_max, z_c_ini, ustar_a_min

  implicit none
  private
  public :: skinsst_init, skinsst_run, skinsst_finalize
  real(kind=kind_phys), parameter :: thin = 0.01, &   ! min. ice thickness (m)
                                     frz = 273.15, &  ! freezing point of water (K)
                                     tmelt = 272.95   ! melting point used for ice (K)
contains

  subroutine skinsst_init()
  end subroutine skinsst_init

  subroutine skinsst_finalize()
  end subroutine skinsst_finalize

!>\defgroup gfs_ocean_main GFS Simple Ocean Scheme Module
!! This subroutine calculates thermodynamical properties over
!! open water.
!! \section arg_table_skinsst_run Argument Table
!! \htmlinclude skinsst_run.html
!!

  subroutine skinsst_run(                                         &
    im,              & ! horiz. loop extent                 in
    iter,            & ! ccpp loop counter                  in
    wet,             & ! .true. at ocean & lake points      inout
    oceanfrac,       & ! cell portion covered by ocean      in
    timestep,        & ! model timestep                     in
    xlon_d, xlat_d,  & ! longitude, latitude                in
    sfcemis,         & ! sea surface emissivity             in
    ulwflx,          & ! upwelling LW flux                  inout
    dlwflx,          & ! absorbed downwelling LW flux       in
    sfcnsw,          & ! net SW flux, pos.down              in
    tsfco,           & ! ocean/lake top layer temperature   inout
    psfc,            & ! surface pressure                   in
    wind,            & ! atm. mid-layer 1 wind              in
    stress,          & ! wind stress (N/m^2)                in
    plyr1,           & ! atm. mid-layer 1 pressure          in
    tlyr1,           & ! atm. mid-layer 1 temperature       in
    qlyr1,           & ! atm. mid-layer 1 humidity          in
    ulyr1,           & ! atm. mid-layer 1 zonal wind        in
    vlyr1,           & ! atm. mid-layer 1 meridional wind   in
    compres,         & ! adiabat.compression factor         in
    cm,              & ! drag coeff for momentum            in
    ch,              & ! drag coeff for heat and moisture   in
    hvap,            & ! latent heat of evaporation         in
    cp,              & ! specif.heat of air                 in
    rd,              & ! gas constant of dry air            in
    eps,             & ! ratio of gas constants, rd/rv      in
    sbc,             & ! stefan-boltzmann constant          in
    lakedepth,       & ! lakedepth                          in
    tskin,           & ! skin temp                          inout
    skinold,         & ! previous tskin                     inout
    temwat,          & ! lake water temperature             inout
    tice,            & ! lake ice temperature               inout
    hice,            & ! lake ice thickness                 inout
    fice,            & ! sea/lake ice fraction              inout
    xtinct,          & ! extinction coefficient             inout
    islmsk,          & ! ocean/land/ice = 0/1/2             inout
    islmsk_cice,     & ! ocean/land/ice = 0/1/2             inout
    icy,             & ! flag_nonzero_sea_ice_sfc_fraction  inout 
    flxold,          & ! previous lake sfc heat flux        inout
    dt_cool,         & ! skin layer cooling amount          inout
    dt_warm,         & ! warm-layer surface warming amount  out
    z_c,             & ! sub-layer cooling thickness        out
    qsat,            & ! saturation specif. humidity        out
    evap,            & ! kinematic latent heat flux, pos.up out
    hflx,            & ! kinematic sensible heat flux       out
    ep,              & ! potential latent heat flux         out
    cmm,             & ! momentum exchange coeff            out
    chh,             & ! thermal exchange coeff             out
    lseaspray,       & ! sea spray flag                     in
    fm,              & ! Monin-Obukhov function at surface  in
    fm10,            & ! Monin-Obukhov function at 10m      in
    errmsg, errflg)

    implicit none

    ! --- input:
    integer, intent(in)                                 :: im, iter
    logical, intent(in)                                 :: lseaspray
    real(kind=kind_phys), dimension(:), intent(in)      :: xlon_d, xlat_d, &
         sfcemis, dlwflx, sfcnsw, wind, psfc, plyr1, tlyr1, qlyr1,     &
         ulyr1, vlyr1, cm, ch, compres, stress, fm, fm10, oceanfrac, lakedepth
    real(kind=kind_phys), intent(in)                    :: timestep, hvap, cp, rd, eps, sbc

    ! --- inout:
    real(kind=kind_phys), dimension(:), intent(inout)   :: ulwflx, tsfco, tskin, dt_cool, hice, fice, tice
    real(kind=kind_phys), dimension(:), intent(inout)   ::             &
         skinold,   & ! previous skin temperature
         temwat,    & ! lake water temperature
         xtinct,    & ! SW extinction coefficient
         flxold       ! previous lake surface heatflux
    integer, dimension(:), intent(inout)                :: islmsk, islmsk_cice
    logical, dimension(:), intent(inout)                :: wet, icy

    ! --- output:
    real(kind=kind_phys), dimension(:), intent(out)     :: evap, hflx, ep, qsat, cmm, chh, dt_warm, z_c
    character(len=*), intent(out)                       :: errmsg
    integer, intent(out)                                :: errflg

    ! --- locals:
    integer :: i, n, loop
    real :: alon, alat, virt, rho_air, rho_wat, pvap, tsq, piston, wgt, vel, &
               temdif, & ! vertical temperature difference
               dfloss, & ! heat loss by downward diffusion
               nonsol    ! sum of nonsolar air-sea fluxes (pos.up)
               
    real, parameter :: spcifh = 3990. ! seawater specific heat
    real, parameter :: grav   = 9.806 ! gravity
    real, parameter :: sss    = 34.7  ! sea surface salinity

    integer, parameter :: itmax = 5   ! regula falsi iterations
    real :: rnl_ts, hs_ts, rf_ts, alpha, beta, rch, ustar,              &
            hist(0:itmax) = 0., x1, x2, x3, y1, y2, dif1, dif2, dif3

    ! variables for sea spray effect
    real(kind=kind_phys) :: f10m, u10m, v10m, ws10, ru10, qss1, bb1, hflxs, evaps, ptem, tem
    real(kind=kind_phys), parameter :: alps=0.75, bets=0.75, gams=0.15, &
                                       ws10cr=30., conlf=7.2e-9, consf=6.4e-8

    logical :: doprint, details, frstrip
    real(kind=kind_phys) :: kd_par, totflx, oldflx, testlon, testlat, kd_fac, small=0.05
    external kd_par

    real, parameter :: dz      = 2.0        ! nominal z increment in diffusion eqn
    real, parameter :: dffus   = 1.43e-7    ! thermal diffusivity (m^2/sec)
    real, parameter :: wipout  = 3600.      ! relax.time (sec) for warm-lyr wipeout
    real, parameter :: homog   = 8.         ! wind speed needed for homogenization
    real, parameter :: dfloss_min = 0.02    ! min dfloss at night

  ! real(kind=kind_phys), parameter :: alon1=289.12, alat1=66.19, alon2=281.42, alat2=72.72
    real(kind=kind_phys), parameter :: alon1=-999.,  alat1=-999., alon2=-999., alat2=-999.

    doprint(alon, alat) = abs(testlon - alon) < small .and. abs(testlat - alat) < small

    ! --- piston velocity: molecular diffusion when vel = 0.
    ! --- piston vel. set to wipe out warm layer when vel > homog
    !piston(vel) = dffus / dz + min(1., vel / homog)      * dz / wipout  ! linear
    !piston(vel) = dffus / dz + min(1., vel / homog)**1.5 * dz / wipout  ! non-linear
    !piston(vel) = dffus / dz + min(1., vel / homog)**2   * dz / wipout  ! quadratic
    ! --- piston velocity: prorated between molecular diffusion when vel = 0.
    ! --- and total homogenization when vel reaches homog
    !wgt = min(1., vel / homog)
    !wgt = min(1., vel / homog)**1.5
    !wgt = min(1., vel / homog)**2
    piston(vel,wgt) = (1.-wgt) * dffus / dz + wgt * dz / wipout

    errflg = 0
    errmsg = ""
    if (iter > 1) return

    call get_testpt(testlon, testlat)

    do i = 1, im
      alon = xlon_d(i)
      alat = xlat_d(i)

      if (fice(i) == 1. .and. oceanfrac(i) == 0.) then ! 100% lake ice
        print 99,'reset lakeice lon,lat=',xlon_d(i),xlat_d(i),  &
       'hice',hice(i),                                          &
       'tice',tice(i)-frz,                                      &
       'tskin',tskin(i)-frz

        fice(i)  = 0.9999    ! Allow for a tiny amount of "wet" by setting fice(i) = 0.9999
        wet(i)   = .true.
        icy(i)   = .true.
        islmsk(i)= 2
        tskin(i) = tice(i)
      end if ! Checking for 100% lake ice

      if (wet(i)) then

        if (doprint(alon,alat) .or.  &
         (abs(alon-alon1) < small .and. abs(alat-alat1) < small) .or. &
         (abs(alon-alon2) < small .and. abs(alat-alat2) < small) ) then
          print 99,'entering skinsst   lon,lat=',alon,alat,           &
         'tsfco',tsfco(i)-frz,             & ! water temperature
         'twat',temwat(i)-frz,             & ! water temperature
         'tskin',tskin(i)-frz,             & ! water temperature
      !  'xtinct',xtinct(i),               & ! extinction coefficient
         'hice',hice(i),                   & ! ice thickness
         'ocnfrac',oceanfrac(i),           & ! ocean fraction
      !  'stress',stress(i),               & ! wind stress (N/m^2)
      !  'sfcemis',sfcemis(i),             & ! sfc emissivity
      !  'wind',wind(i),                   & ! surface wind
      !  'pstonE3',piston(wind(i),wgt)*1.e3,& ! piston velocity
         'sfcnsw',sfcnsw(i),               & ! total sky net SW flx into ocean
         'dlwflx',dlwflx(i),               & ! absorbed downwelling LW flux
         'ulwflx',ulwflx(i),               & ! upwelling LW flux
      !  'psfc',psfc(i)*.01,               & ! surface pressure (mb)
      !  'plyr1',plyr1(i)*.01,             & ! atm.layer 1 presure
      !  'tlyr1',tlyr1(i)-frz,             & ! atm.layer 1 air temp
      !  'qlyr1',qlyr1(i)*1.e3,            & ! atm.layer 1 humidity (g/kg)
      !  'sigma_t',sig(tlyr1(i)-frz,sss),  & ! sea water density - 1000
      !  'compres',compres(i),             & ! midlyr-to-sfc adiab.compression
         'dcoolE2',dt_cool(i)*100.,        & ! previous dtcool
         'skinold',skinold(i)-frz            ! previous tskin
          if (oceanfrac(i)==0.) print '(2f7.2,a)',alon,alat,' is -lake- point'
        end if
 99  format (/a,2f7.2,(25(a8,"=",f7.2)))
 98  format (/a,2f7.2/(4(a8,"=",es11.4)))
 97  format (/a,2f7.2/(4(a8,"=",f11.6)))

        virt    = tlyr1(i) * (1. + (eps - 1.) * qlyr1(i))
        rho_air = plyr1(i) / (rd * virt)
        rch     = rho_air * cp * ch(i) * wind(i)  ! W/m^2/deg
        cmm(i)  = cm(i) * wind(i)
        chh(i)  = rho_air * ch(i) * wind(i)
        ep(i)   = 0.
        rho_wat = 1000. + sig(tsfco(i) - frz, sss)
        alpha   = -dsigdt(tsfco(i) - frz, sss) / rho_wat
        beta    =  dsigds(tsfco(i) - frz, sss) / rho_wat
        ustar   = sqrt(stress(i) / rho_air)       ! air friction velocity
        wgt = min(1., wind(i)/homog)**2     ! quadratic

        temdif  = 0.
        dfloss  = 0.
        if (skinold(i) == 0.) then              ! use skinold=0 as indicator for t=0
          frstrip   = .true.
          flxold(i) = 0.                                  ! old heat flux over lake
          dt_cool(i)= 0.

          if (oceanfrac(i) == 0. ) then          ! lake points
            hice(i) = fice(i)*hice(i)
            if (hice(i) < thin) then            ! ignore initial thin ice 
              if (hice(i) > 0.) print 99,'skinsst thin  lon,lat=',alon,alat, &
               'hice',hice(i),                                               &
               'tsfco',tsfco(i)-frz,                                         &
               'tice',tice(i)-frz
              hice(i)        = 0.
              fice(i)        = 0.
              islmsk(i)      = 0
              islmsk_cice(i) = 0
              icy(i)         = .false.
            else
              fice(i)        = 0.9999
              islmsk(i)      = 2
              islmsk_cice(i) = 2
              icy(i)         = .true.
            end if
            temwat(i) = max(tmelt,tsfco(i))        ! lake temp
          end if

          kd_fac = max(1., min(4., 50.*kd_par(alon,alat) -1.))    ! x4 at 0.1
          xtinct(i) = min(.3, kd_par(alon,alat) * kd_fac) ! from Son & Wang (2015)
        else
          frstrip  = .false.
          tskin(i) = skinold(i)                      ! previous tskin
          if (oceanfrac(i) == 0.) tsfco(i)=temwat(i) ! lake points
        end if  ! skinold

        details = .false.
        ! --- surface cooling by downward heat diffusion
        if (.not. icy(i)) temdif = tskin(i) + dt_cool(i) - tsfco(i)
        if (temdif > 0.) then
          dfloss = temdif * timestep * piston(wind(i),wgt) / dz
          ! --- at night,make sure tskin reaches tsfdo in a finite time
          if (sfcnsw(i) <= 0.) dfloss = max(dfloss_min, dfloss)
          dfloss   = min(dfloss, temdif)
          tskin(i) = tskin(i) - dfloss
        end if                                  ! temdif > 0

        ! --- evaluate warm-layer increment
        dt_warm(i) = 0.
        if (sfcnsw(i) > 0.) then               ! daytime
          dt_warm(i) = sfcnsw(i) * timestep * xtinct(i) / (rho_wat * spcifh)
          if (.not. icy(i)) tskin(i) = tskin(i) + dt_warm(i)      ! dt_warm is cumulative
        end if

        ! --- start cool-skin iteration, using REGULA FALSI (aiming for x_n = y_n)
        ! --- x1, x2, x3, y1, y2 are consecutive dt_cool approximations.
        x1 = -.5
        x2 = +.5

        call surflx(nonsol, tskin(i) + x1, tlyr1(i) * compres(i), qlyr1(i),   &
             psfc(i), hflx(i), qsat(i), evap(i), hvap / cp, eps, rch, sbc,    &
             sfcemis(i), dlwflx(i), ulwflx(i), alon, alat, details)

        call coolskin(ustar, nonsol, sfcnsw(i), evap(i), sss, alpha,          &
                      beta, rho_wat, rho_air, tskin(i) + x1, grav, hvap,      &
                      y1, z_c(i), alon, alat, details)

        dif1 = y1 - x1
        if (y1 .ne. 0.) then
          do loop = 1, itmax
            call surflx(nonsol, tskin(i) + x2, tlyr1(i) * compres(i), qlyr1(i), &
                 psfc(i), hflx(i), qsat(i), evap(i), hvap / cp, eps, rch, sbc,  &
                 sfcemis(i), dlwflx(i), ulwflx(i), alon, alat, details)

            call coolskin(ustar, nonsol, sfcnsw(i), evap(i), sss, alpha,        &
                          beta, rho_wat, rho_air, tskin(i) + x2, grav, hvap,    &
                          y2, z_c(i), alon, alat, details)
            
            dif2 = y2 - x2

            if (details) print '(a,3es11.3,i7)','(skinsst)  x1,y1,y1-x1 =', x1, y1, dif1, loop
            if (details) print '(a,3es11.3,i7)','(skinsst)  x2,y2,y2-x2 =', x2, y2, dif2, loop

            x3 = (x1 * dif2 - x2 * dif1) / (dif2 - dif1)  ! regula falsi

            if (abs(dif2) > 1.e-4) then                ! test for convergence
              if (abs(dif1) > abs(dif2)) then
                x1   = x2
                y1   = y2
                dif1 = dif2
              end if
              x2 = x3
            else
              ! --- dt_cool is not cumulative => subtract previous dt_cool from tskin
              if (.not. icy(i)) tskin(i) = tskin(i) + dt_cool(i) - y2     ! new minus old
              dt_cool(i) = y2                             ! save new dt_cool for next step
              exit                                        ! all done
            end if
            hist(loop) = y2
          end do

          if (abs(dif2) > 1.e-4) then
            print '(a,3f8.2/(11f7.2))', 'dt_cool not converging at lon,lat', &
                  alon, alat, hist(loop-1), (hist(n), n=1,loop-1)
          end if
        end if ! y1 nonzero

        if (oceanfrac(i) == 0. .and. .not. frstrip) then ! lake points
          call surflx(nonsol, tskin(i), tlyr1(i) * compres(i), qlyr1(i),     &
             psfc(i), hflx(i), qsat(i), evap(i), hvap / cp, eps, rch, sbc,   &
             sfcemis(i), dlwflx(i), ulwflx(i), alon, alat, details)

          ! --- use rudimentary energy loan lake model 'enloan' 
          ! --- it forms new ice or melt ice, let ice3lay calculate ice thickness
          totflx = sfcnsw(i) - nonsol

          ! --- average totflx over 2 time steps to suppress comput.mode in enloan
          oldflx    = flxold(i)
          flxold(i) = totflx
          totflx    = .5 * (totflx + oldflx)

          call enloan(timestep, totflx, temwat(i), tice(i), hice(i), tskin(i), skinold(i), &
                    lakedepth(i), alon, alat, doprint(alon,alat))

          if (hice(i) > thin ) then
            fice(i)        = 0.9999
            islmsk(i)      = 2
            islmsk_cice(i) = 2
            icy(i)         = .true.
          else
            fice(i)        = 0.
            tice(i)        = tmelt
            islmsk(i)      = 0
            islmsk_cice(i) = 0
            icy(i)         = .false.
          end if
         
 971  format (/a,2f7.2,(8(a8,"=",f8.2)))
          if (doprint(alon,alat) .or.                                     &
             (abs(alon-alon1) < small .and. abs(alat-alat1) < small) .or. &
             (abs(alon-alon2) < small .and. abs(alat-alat2) < small) )    &
            print 971,'qq2 skin  lon,lat=', alon, alat,                   &
            'hice',hice(i),                                               &
            'tice',tice(i)-frz,                                           &
            'tskin',tskin(i)-frz,                                         &
            'twat',temwat(i)-frz,                                         &
            'tsfco',tsfco(i)-frz
        end if ! done at lake points by enloan

        skinold(i) = tskin(i)

 ! --- according to GFS_surface_composites_inter.F90,
 ! --- dlwflx is the absorbed portion of downwelling LW flux.
 ! --- hence, the total downwelling flux is dlwflx/sfcemis
 ! --- and the reflected part is (1-sfcemis)*dlwflx/sfcemis

        ulwflx(i) = ulwflx(i) + dlwflx(i) * (1. - sfcemis(i)) / sfcemis(i)

        if (lseaspray) then
          f10m = fm10(i) / fm(i)
          u10m = f10m * ulyr1(i)
          v10m = f10m * vlyr1(i)
          ws10 = max(min(sqrt(u10m*u10m + v10m*v10m), ws10cr), 1.)
          
          tem  = .015 * ws10 * ws10
          ru10 = 1. - .087 * log(10. / tem)
          qss1 = fpvs(tlyr1(i))
          qss1 = eps * qss1 / (plyr1(i) + (eps - 1.) * qss1)
          
          tem  = rd * cp * tlyr1(i) * tlyr1(i)
          tem  = 1. + eps * hvap * hvap * qss1 / tem
          bb1  = 1. / tem
          
          evaps = conlf * (ws10**5.4) * ru10 * bb1
          evaps = evaps * rho_air * hvap * (qss1 - qlyr1(i))
          evap(i) = evap(i) + alps * evaps
          
          hflxs = consf * (ws10**3.4) * ru10
          hflxs = hflxs * rho_air * cp * (tskin(i) - tlyr1(i))
          ptem  = alps - gams
          hflx(i) = hflx(i) + bets * hflxs - ptem * evaps
        endif

 90  format (/a,2f7.2,(15(a8,"=",f8.2)))
        if (doprint(alon,alat) .or.  &
       (abs(alon-alon1) < small .and. abs(alat-alat1) < small) .or. &
       (abs(alon-alon2) < small .and. abs(alat-alat2) < small) )    &
        print 90,'exiting skinsst   lon,lat=',alon,alat,            &
     !  'virt',virt-frz,                  & ! virtual air temp
     !  'rho_air',rho_air,                & ! air density
     !  'pvap',pvap,                      & ! satur. vapor pressure (mb)
     !  'qsat',qsat(i),                   & ! satur. specif.humidity
     !  'hflx',hflx(i),                   & ! sensible heat flux
     !  'evap',evap(i),                   & ! latent heat flux
     !  'nonsol',nonsol,                  & ! net non-solar surface flux
        'sfcnsw',sfcnsw(i),               & ! net solar surface flux
     !  'ulwflx',ulwflx(i),               & ! upwelling LW flux
        'dwarmE2',dt_warm(i)*100.,        & ! temperature increment due to SW
        'dcoolE2',dt_cool(i)*100.,        & ! cool-skin temperature correction
        'tskin',tskin(i)-frz,             & ! skin temperature
        'tdifE2',temdif*100.,             & ! difference tskin - tsfco
        'lossE2',dfloss*100.,             & ! heat loss by dnwd diffusion
        'tsfco',tsfco(i)-frz,             & ! ocean top layer temperature
        'hice',hice(i),                   &
        'tice',tice(i)-frz

        ! --- save (tskin - top layer T) for diagnostic purposes
        dt_warm(i) = tskin(i) - tsfco(i)

        ! --- convert fluxes from W/m^2 to "kinematic" (velocity x fluxed variable)
        hflx(i) = hflx(i) / (rho_air * cp)   ! deg m/sec
        evap(i) = evap(i) / (rho_air * hvap) ! m/sec
      end if ! wet
    end do   ! im loop

    return
  end subroutine skinsst_run


  subroutine coolskin(ustar_a, f_nsol, f_sol_0, evap, sss, alpha, beta, &
                      rho_w, rho_a, ts, grav, latnt, deltat_c, z_c, alon, alat, doprint)
    ! upper ocean cool-skin parameterization, Fairall et al, 1996.
    implicit none

    logical, intent(in) :: doprint
    real(kind=kind_phys), intent(in)  :: ustar_a, f_nsol, f_sol_0, evap, &
                                         sss, alpha, beta, rho_w, rho_a, ts, grav, latnt, alon, alat
    real(kind=kind_phys), intent(out) :: deltat_c, z_c

    real(kind=kind_phys) :: xi, hb, ustar1_a, bigc, deltaf, fxp

    if (doprint) print 98, 'entering coolskin   lon,lat=', alon, alat, &
         'ustar_a', ustar_a, 'f_nsol', f_nsol, 'f_sol_0', f_sol_0,     &
         'evap', evap, 'rho_w', rho_w, 'rho_a', rho_a, 'ts', ts - frz, 'zc_ini', z_c_ini * 1.e3

98  format (/a,2f7.2/(4(a8,"=",es11.4)))

    z_c      = z_c_ini ! initial guess
    ustar1_a = max(ustar_a, ustar_a_min)

    call sw_rad_skin(z_c, fxp)
    deltaf = f_sol_0 * fxp
    hb     = alpha * (f_nsol - deltaf) + beta * sss * cp_w * evap / latnt
    bigc   = 16. * grav * cp_w * (rho_w * visw)**3 / (rho_a * kw)**2

    if (hb > 0) then
      xi = 6. / (1. + (bigc * hb / ustar1_a**4)**0.75)**0.3333333
    else
      xi = 6.0
    endif
    
    z_c = min(z_c_max, xi * visw / (sqrt(rho_a / rho_w) * ustar1_a))
    call sw_rad_skin(z_c, fxp)

    deltaf = f_sol_0 * fxp
    deltaf = f_nsol - deltaf
    
    if (deltaf > 0) then
      deltat_c = deltaf * z_c / kw
    else
      deltat_c = 0.
      z_c      = 0.
    endif

    if (doprint) print 98, 'exiting coolskin   lon,lat=', alon, alat, &
         'fxp', fxp, 'deltaf', deltaf, 'hb', hb, 'bigc', bigc, 'xi', xi, &
         'delt_c', deltat_c, 'z_c', z_c

    return
  end subroutine coolskin


  subroutine sw_rad_skin(z, fxp)
  ! original name: elemental subroutine sw_ohlmann_v1(z,fxp)
  ! fraction of the solar radiation absorbed by the ocean at the depth z
    implicit none
    real(kind=kind_phys), intent(in)  :: z
    real(kind=kind_phys), intent(out) :: fxp

    if (z > 0) then
       fxp = .065 + 11. * z - 6.6e-5 / z * (1. - exp(-z / 8.0e-4))
    else
       fxp = 0.
    endif
  end subroutine sw_rad_skin


  subroutine surflx(    &
   nonsol,              & ! sum of nonsolar heat fluxes, pos.up
   tskin,               & ! skin temperature
   tlyr1,               & ! temperature in lowest atmo layer
   qlyr1,               & ! sfc.humidity in lowest atmo layer
   psfc,                & ! surface pressure
   hflx,                & ! sensible heat flux, pos.up                  (out)
   qsat,                & ! satur.specf. humidity                       (out)
   evap,                & ! latent heat flux, pos.up                    (out)
   elocp,               & ! heat of evaporation over specif.heat, hvap/cp
   eps,                 & ! ratio of air/vapor gas constants
   rch,                 & ! rho * cp * ch * wind  [W/deg]
   sbc,                 & ! stefan-boltzmann constant
   sfcemis,             & ! sea surface emissivity
   dlwflx,              & ! absorbed downwelling LW flux, pos.down
   ulwflx,              & ! surface-emitted LW flux, pos.up             (out)
   alon,alat,doprint)

! --- compute sum of nonsolar air-sea fluxes
! --- watch out for nonstandard sign convention:
! --- dlwflx is pos.down, all other fluxes pos.up.

    implicit none
    
    real, intent(in)    :: tskin, tlyr1, qlyr1, psfc, elocp, eps, rch, sbc, sfcemis, dlwflx, alon, alat
    logical, intent(in) :: doprint
    real, intent(out)   :: nonsol, qsat, evap, hflx, ulwflx
    real                :: pvap

    if (doprint) print 99, 'entering surflx   lon,lat=', alon, alat, &
         'nonsol', nonsol, 'tskin', tskin - frz, 'tlyr1', tlyr1 - frz

    pvap   = fpvs(tskin)
    qsat   = eps * pvap / (psfc + (eps - 1.) * pvap)
    evap   = elocp * rch * (qsat - qlyr1)
    hflx   = rch * (tskin - tlyr1)
    ulwflx = sfcemis * sbc * tskin**4
    nonsol = hflx + evap + ulwflx - dlwflx

    if (doprint) print 99,'exiting surflx   lon,lat=',alon,alat,          &
     'tskin',tskin-frz, & ! skin temperature
     'psfc',psfc*.01,   & ! surface pressure (mb)
     'pvap',pvap,       & ! saturation vapor pressure
     'qsat',qsat*1.e3,  & !saturation specif. humidity (g/kg)
     'evap',evap,       & ! latent heat flux
     'hflx',hflx,       & ! sensible heat flux
     'ulwflx',ulwflx,   & ! upwelling long-wave flux
     'dlwflx',dlwflx,   & ! downwelling long-wave flux
     'nonsol',nonsol      ! sum of nonsolar heat fluxes (pos.up)
 99  format (/a,2f7.2,(5(a8,"=",f7.2)))
 98  format (/a,2f7.2/(4(a8,"=",es11.4)))

    return
  end subroutine surflx


  subroutine enloan(delt, surflx, temwat, tice, hice, tskin, skinold,   &
                    lakedepth, alon, alat, doprint)
! --- single-column version of 'energy loan' ice model.
! --- ice amount represents energy 'loaned' to water column to prevent
! --- wintertime cooling below freezing level. 'loan' is paid back in summer.

    implicit none
    
    logical, intent(in) :: doprint
    real, intent(in)    :: delt, alon, alat, lakedepth
    real, intent(out)   :: tskin
    real, intent(inout) ::                              &
    surflx,      & ! net total heat flux between atm and ice (W/m^2)
    hice,        & ! grid-box averaged ice thickness (m)
    temwat,      & ! mixed layer temperaure
    tice,        & ! ice surface temperature
    skinold        ! previous ice surface temperature

    real ::              &
    rhoice=917.,         & ! ice density (kg/m^3)
    rhowat=1000.,        & ! water density (kg/m^3)
    kice=2.04,           & ! heat conductivity in ice (W/m/deg)
    fusion=334.e3,       & ! latent heat of fusion (J/kg)
    rate=.2/3600.,       & ! max. ice melting rate (m/sec)
!   fluctn=3./3600,      & ! limit on tice fluctuation (deg/sec)
    fluctn=2./3600,      & ! limit on tice fluctuation (deg/sec)
    spcifh=4190.,        & ! specific heat of water (J/kg/deg)
    dpmin=20.              ! nominal mixed layer depth (m)
    real :: tnew, borrow, paybak, avail, dpth

! --- energy loan: add extra energy to the ocean to keep SST from dropping
! --- below tmelt in winter. return this borrowed energy to the 'energy bank'
! --- in summer as quickly as surflx > 0 allows.

    borrow = 0.
    paybak = 0.
    dpth   = min(dpmin, max(20., lakedepth))
    tnew   = temwat + surflx * delt / (rhowat * spcifh * dpth)

   if (doprint) print 97,'entering enloan     lon,lat=',alon,alat,      &
    'surflx',surflx,                                                    &
    'hice',hice,                                                        &
    'temwat',temwat-frz,                                                &
    'tnew',tnew-frz,                                                    &
    'tice',tice-frz,                                                    &
    'skinold',skinold - frz
99  format (/a,2f7.2/(5(a8,"=",f7.2)))
98  format (/a,2f7.2/(5(a8,"=",es11.4)))
97  format (/a,2f7.2,(5(a8,"=",f11.6)))
971 format (/a,2f7.2,(9(a8,"=",f11.4)))

    if (surflx < 0.) then        ! cooling
      if (tnew > tmelt) then 
        if (doprint) print 971, 'enloan action 1     lon,lat=', alon, alat, 'tnew', tnew - frz, 'temwat', temwat - frz
        temwat = tnew
      else
        ! --- borrow energy to keep temwat from dropping below tmelt
        borrow = (tmelt - tnew) * rhowat * spcifh * dpth / delt
        temwat = tmelt
        hice   = hice + borrow * delt / (rhoice * fusion)
        if (doprint) print 971,'enloan action 2     lon,lat=',alon,alat,  &
          'tnew',tnew-frz,'borrow',borrow,'surflx',surflx,'hice',hice,    &
          'temwat',temwat-frz
      end if
    else                            ! warming
      if (hice > 0.) then
        ! --- return the borrowed amount whenever tnew > tmelt
        avail  = (tnew - tmelt) * rhowat * spcifh * dpth / delt                    ! W/m2
        paybak = min(hice * rhoice * fusion / delt, avail, rate * rhoice * fusion) ! W/m2
        hice = hice - paybak * delt / (rhoice * fusion)                            ! m
        temwat = tnew - paybak * delt / (rhowat * spcifh * dpth)                   ! K
        if (doprint) print 971,'enloan action 3     lon,lat=',alon,alat,  &
          'tnew',tnew-frz,'temwat',temwat-frz,'tice',tice-frz,           &
          'paybak',paybak,'surflx',surflx,'hice',hice
      else
        temwat = tnew
      end if
    end if         ! surflx

    ! --- compute ice surface temperature
    if (hice > thin) then
! --- assume zero flux divergence at ice surface, so tice must satisfy:
! --- surflx = (tice-temwat)*kice/hice
      tice = min(tmelt, temwat + hice * surflx / kice)
! --- put limits on tice tendency
      tice = max(skinold - fluctn * delt, min(skinold + fluctn * delt, tice))

     if (doprint) print 971,'enloan action 4     lon,lat=',alon,alat,     &
      'tnew',tnew-frz,'flxice',surflx,'hice',hice,'tice',tice-frz
      tskin = tice
    else
      tskin = temwat
    end if
    skinold = tskin

    if (doprint) print 97,'exiting enloan      lon,lat=',alon,alat,      &
    'hice',hice,                                                         &
    'temwat',temwat-frz,                                                 &
    'tice',tice-frz,                                                     &
    'tnew',tnew-frz,                                                     &
    'tskin',tskin-frz

    return
  end subroutine enloan

end module skinsst


subroutine get_testpt(testlon, testlat)
  ! --- define test point for detailed diagnostic
  implicit none
  real, intent(out) :: testlon, testlat
!  testlon = -999.0;  testlat = -999.0

!  testlon = 279.12 ; testlat = 42.00  ! high-lat lake
!  testlon = 273.58 ; testlat = 47.57  ! high-lat lake
!  testlon = 274.14 ; testlat = 46.89  ! lake superior
!  testlon = 278.88 ; testlat = 42.24  ! lake erie
!  testlon = 48.48  ; testlat = 44.02  ! caspian sea
!  testlon = 53.44  ; testlat = 37.48  ! caspian sea
!  testlon = 272.60 ; testlat = 48.70  ! lake superior
!  testlon = 273.39 ; testlat = 47.79  ! lake superior
!  testlon = 271.92 ; testlat = 47.15  ! lake superior
!  testlon = 292.34 ; testlat = 66.86
!  testlon = 245.31 ; testlat = 61.72  ! great slave lake
!  testlon =  60.28 ; testlat = 67.99
!  testlon = 107.04 ; testlat = 53.05  ! lake baikal
!  testlon =  73.20 ; testlat = 69.03  ! ob river
!  testlon =  73.53 ; testlat = 68.07  ! ob river
!  testlon =   0.84 ; testlat =-15.63
!  testlon = 233.41 ; testlat = 43.47
!  testlon =  80.65 ; testlat =  0.13  ! c384
!  testlon =  52.25 ; testlat = 38.27  ! lake c192
!  testlon = 240.39 ; testlat =  1.22  ! c192 tst
!  testlon =  80.78 ; testlat =  0.26  ! c192
!  testlon = 273.00 ; testlat = 43.18  ! c384
!  testlon = 273.13 ; testlat = 43.65  ! c192
   testlon = 336.92 ; testlat = 77.57  ! c192

!  print '(a,2f8.2)','(get_testpt) set test point location',testlon,testlat

   return
   end subroutine get_testpt

   real function kd_par(deglon,deglat)
!  Son and Wang (2015): Diffuse attenuation coefficient of the photosynthetically available
!  radiation Kd(PAR) for global open ocean and coastal waters
! --- ipar = aa + bb *log(kd_par) at 1x1 deg resolution; kd_par: 0.03-0.3, ipar:1-9
! --- kd_par = exp((ipar-aa)/bb)

   implicit none
   real,intent(IN) :: deglon,deglat
   real, parameter:: aa=13.1830, bb=3.4744
   integer :: ipar(360,180),i,j,k
   character(len=6480) :: char(0:9)

   char(0)=     &
"444445555555666666665666666665556555555555555555566655544444433333344445555544444555555555555567999999999999999999999999998876555599999999997999767766666666666666666666776677777777&
444445555555566666666656586566557665555555555555566655544444443333444445555544444555566555555557999999999999999999999999998877755559999999998999766666676666666666666666777777777777&
444445555555566666665665866556555755555555555555566555544444444444444455555554455555666555555557999999999999999999999999998877655757999999999899766666676766666666666666777777777777&
444445555555566666666666668595555855655555555555566655544444444444444455555555555556666555555555999999999999999999999999998877655555599999999988776667777766666666666666779777777777&
444445555555566666666666666565555555655555555555566655544444444444445555555555555556666655555559999999999999999999999999998877655555599999999999776677777776666666666666777577777777&
444445555555666666666666666866555565655555555555566655544444444444455555555555555556666655555579999999999999999999999999998877655555599999999999977679887777666666666666776877777777&
444445555555666666678666665565655585555555555555566655544444444444555555666555555566666666755699999999999999999999999999998887655555588999999999887798988776666666666666777877777777&
444445555555666666666566666555555585555555555555566555554444444455555556666655555566776666656799999999999999999999999999998887655555559999999999898799998766666666666666777677777777&
444445555556666666666556666655558755555555555555666555555444455555556666666665555666776667666799999999999999999999999999999887655655559999999999999799998866666666666666667667777777&
444455555556666666777555666655555655555555555555566555555555555555566666776665556667777789977999999999999999999999999999998898655555759988999999999889999977666666666667668577777777&
444455555556666677776655656555555555555555555555666655555555555555666677776666666667887999999999999999999999999999999999988898655455589999999999899979999877666666666666677877788888&
444455555556666677788565666655555565555555555555666555555555555566666777776666666667999999999999999999999999999999999999987555555455999998999999898899989997676666666666787877888888&
444455555566666777788566656655555557555555555555666555555555555666777799888886666679999999999999999999999999999999999999876445555458998999999999998999999998776666666667997767898888&
444455555566666777778555655855555875555555555556666655555555566677889999998887778899999999999999999999999999999999999999876444455459996799999999999999999999777666666667998777888888&
444455555566666777777656556555555555555555555556666655555555666799999999999998899999999999999999999999999999999999999998776444455459656999999999989989999999977666666668998878888888&
444555555566667777776656655555556555555655555556666655555556778999999999999999999999999999999999999999999999999999999998764444555567558999999999889999999998978666666679778788888888&
444555555566667777788555555575956555556555555566666665555667999999999999999999999999999999999999999999999999999999999988644444445566589999999999989999999999998766666689887888888888&
444555555566667777887555555555555555555555555566666666567999999999999999999999999999999999999999999999999999999999999987634444445555599999999999989999999999997776666769987778888888&
444555555566667777899555555555555555555555555566665566679999999999999999999999999999999989999999999999999999999999999987634444444555899999999999989999999999999876667769868778888888&
444555555566667777888555555555555555555555555566665566699999999999999999999999999999999999999999999999999999999999999987444444444598999999999999999999999999999976667666766888888888&
444555555566666777777555555555656555555555555566665566679999999999999999999999999999999999999999999999999999999999999987656444445899999999999999999999999999999776666767987888888887&
444555555566666777788555555555755855555555555566665556679999999999999999999999999999999999999999999999999999999999999987665444468999999999999999999999999999999976666779997888888777&
444555555566666677776555555555557555555555555566665555679999999999999999999999999999999999999999999999999999999999999987665444467899999999999999999999999999999986666669796888887777&
444555555566666667766555555555555575555555555566666555679999999999999999999999999999999999999999999999999999999999999987654444467589999999999999999999999999999977666679786888877777&
444455555566666666666555555558555555555555555566666655579999999999999999999999999999999999999999999999999999999999999987654444455569999999999999999999999999999997666687689888777777&
444455555566666666666555555655555555555555555566666665579999999999999999999999999999999999999999999999999999999999999987654444455569999999999999999999999999999977667687699887777777&
444455555556666666766555555865565555555555555566666665559999999999999999999999999999999999999999999999999999999999999987644444457669999999999999999999999999999977667666667777777777&
444455555556666667778565555585555555555555555566666655557999999999999999999999999999999999999999999999999999999999999988644444498888899999999999999999999999999997667667667777777777&
444455555556666667778655555555555555555555555566666555555999999999999999999999999999999999999999999999999999999999999998744444499887799999999999999999999999999997666666666777777777&
444455555556666667777555555555755555555555555566665555555599999999999999999999999986669999999999999999999999999999999998744444688887678999999999999999999999999996766666666777777777&
444455555556666667776565558555555555555555555566665555555557999999999999999999999879999999999999999999999999999999999999994444788997667899999999999999999899999976766766676766666666&
444455555556666677777666555585555555555555555566666555555555699999999999999999999999999999999999999999999999999999999998994444478997667799999999999999989999999966667766677666666666&
444455555556666677777866655655555555555555555566666655555555568999999999999999999999999999999999999999999999999999999986764444578998776799999999999999999999999766666768667666666666&
444455555556666677788866555585555555555555555566666555555555555559999999999999999999999999999999999999999999999999999877644444578887768999999999999999999999899766766668766656666666&
444455555556666677789965554555555555555555555556665555555555544459999999999986679999999999999999999999999999999999994457764444578887777999999999999999999999899766767666769666666666&
444445555556666677777695555556555555555555555556665555555555544445666679999999999999999999999999999999999999999998444999889744788887777999999999999999999999999766767669666555666666"
   char(1)=     &
"444445555556666667776558555555555555555555555556665555555554444444444459999999999999999999999999999999999999998754458999999888999887777999999999999999999999999677767666666655566666&
444445555556666667776555555556555555555555555556666555555554444444444444999999999999999999999999999999999999955544789999999999999887777999999999999999999999999677666676766655555666&
444445555556666666776555555555755555555555555556666555555544444444444444599999999998899999999999999999999999855559999999999999989887779999999999999999999999997677676666766655555555&
444445555555666666778565555555555555555555555556666555555444444444444444489999999665568899999999999999999978556789999999999999999987779999999999999999999999997677666668666655555555&
444445555555666666777565555556555555555555555556666555555444444444444444449999794444445789999999999999999997567789999999999999999997799999999999999999999999997667776667666655555555&
444445555555666666677685555555555555555555555556665555554444444444444444444444444444455578899999999999987766677889999999999999999997999999999999999999999999977667766666666555555555&
444445555555666666666655556555555555555555555556665555554444444544444444444444444444555557788999999998876998888899999999999999997999999999999999999999999999987777766666666655555555&
444445555555666666666666585585554455555555555556665555554444444555599445554444444444555555578889999987678998888899999999999999999999999999999999999999999999999777766666666655555555&
444445555555666666666665755555555445555555555555665555554444444569999999995444444444555555567788888886678998888899999999999999999999999999999999999999999999999777766666866655555555&
444445555555666666666679975555555445555555555555665555544444444579999999995444444444455555556778888877677888888899999999999999999999999999999999999999999999999767766666666655555555&
444445555555666666666778585585555544555555555555665555544444444469999999999444445444455555555677777777667888888899999999999999999999999999999999999999999999998767666666667655555555&
444445555555666666666775555555555445555555555555665555544444444445999999999744445454555555555666777766567788888899999999999999999999999999999999999999999999998766666666666655555555&
444445555555666666666665599585554445555555555665665555544444444444334999999996545454555555555566667666567778888899999879999999999999789999999999999999999999998866666677666655555555&
444455555555666666666665555575554455555555556655665555544444444444333334699999445555455555555555666666667778888898888777999999987897778999999999999999999999998966666666677655555555&
444455555556666666666666569555554555555555556665665555544444444444433333334344445555555555555555566666666778888998889779999999977787779999999999999999999999998766666666766666556666&
444455555556666666667777678576555545555555566655665555544444444444333333333444445555555555555555556677666778889999887799999999977777799999999999999999999999999767666666666655666666&
444455555556666666677778945555555455555555555656655555544444444444333333333444444555545555555555555666667778899999777899999999977778799999999999999999999999999767766666766755666666&
444555555566666666777777565455555555555555555656655555544444444444333333333444444555555555555555555566667768899999777899999999988999999999999999999999999999999769986766667755666666&
444555555566666667777776549557555455555555555656655555544444444444333333333444444555555555555555555666666768899999979999999999999999999999999999999999999999999869976666667766666666&
445555555566666677777777765658555455555555556556655555544444344444333333333444444555555455555555555556666669999999998999999999999999999999999999999999999999999978997666667766666666&
455555555666666777777777745756555555555555555566555555544443334444333333333444444555555445555555555556666667899999867999999999999999999999999999999999999999999976698666666666666666&
555555555666667777777776588755555555555555555556555555544443333443333433333444444555554444555555555555666666789999668999999999999999999999999999999999999999999876679766767766666666&
555555556666677777778889565657554555555555555565555555544443333343333333334444444555554444455555555555666666669998699999999999999999999999999999999999999999999987769967766666666666&
555555556666677777788899455655554555555555555565555555544433333333333333364444445544444444445555555555666666667896699999999999999999999999999999999999999999999977669966866666666666&
555555556666777777888885457857555555555555555665555555544433333333333333334444454444444444444455555555666666666677689999999999999999999999999999999999999999999976666866876766666666&
555555566666777778888889555555554555555555555655555555544433333333333333333344454444444444444444555555566666666666689999999999999999999999999999999999999999999977666767776656777777&
555555566667777788888878545655554555555555555555555555544333333333333333333344444444444444444444445555566666666666699999999999999999999999999999999999999999999977666667776657777777&
555555566667777888888877555555546555555555555555555555544333333333333333333444444444444444444444445555556666666666699999999999999999999999999999999999999999999977666767766698877777&
555555666667778888899988555556545555555555555555555555544333333333333333333344444444444444444444444555556666666666699999999999999999999999999999999999999999999877767666666698777777&
555555666677778888999996555565545555555555555565555555444333333333333333333344444444444444444444444455555566666666699999999999999999999999999999999999999999999877777786666686777777&
555555666677778889999999585555545455555555555555555555444333333333333333333344444444444444444444444455555555556666799999999999999999999999999999999999999999999997777776666676777777&
555555666677778889999995555555444455555555555555555555544333333333333333333344444444444444444444444455555555556667999999999999999999999999999999999999999999999998798777666677777777&
555555666677788899999995555555545455555566555565555555544333333333333333333344444444444444444444444445555555555699999999999999999999999999999999999999999999999999899776666677777777&
555555666677788889999995556555545455555566555555555555444333333333333333333444444444444444444444444445555555556999999999999999999999999999999999999999999999999999999766666777777777&
555555666677778889999975555555544555555666655555555555444333333333333333333444444444444444444444444455555555568999999999999999999999999999999999999999999999999999999766666677777777&
555555666677778889999996555555544455555666655555555555444333333333333333333444444445444444445555445555555555679999999999999999999999999999999999999999999999999999999867666677777777"
    char(2)=     &
"555555666677778888899985555555554455566676655555555555444333333333333333333444444445544444445555555555555566899999999999999999999999999999999999999999999999999999999877666666777777&
555555666677777888887775558657554455566766655555555555444333333333333333333444444444444444745667555555556799999999999999999999999999999999999999999999999999999999999876666666677777&
555555666667777888875865556556664445556556555555555555444333333333333333333444444444444444445555555556679999999999999999999999999999999999999999999999999999999999999876666666667777&
555555666667777788876776558656654455555556555555555555544333333333333333333444444444444444444555555668999999999999999999999999999999999999999999999999999999999999999876666676666777&
555555666667777788887797555666555555555556555555555555544333333333233333333444444444444444445555567778999999999999999999999999999999799999999999999999999999999999999876686666666777&
555555566667777788888797555555555555555555555555555555544333333322333333333444444444444444444555567789999999999999999999999999999999599999999999999999999999999999999776697666666777&
555555566667777788899998555685655555445555555555555555544333333222333333333444444444444444444555566788999999999999999999999999999999999989999999999999999999999999999877666666667777&
555555566667777788899996556665655555555555555555555555544333322222333333333444444444444444444555666877999999999999999999999999999999999999999999999999999999999999999877666666677777&
555555566666777788899996566576655555555555555555555555544433322222333333333444444444444444444555799955565799999999999999999999999999999999999999999999999999999999999877666666677777&
555555566666777788899998556666556555555555555555555555544333322223333333333444444444444444444555675555555599999999999999999999999999999999999999999999999999999999999977666666777777&
555555566666777788889999555666566555555555555555555555544433322223333333333444444444444444444555555555555579999999999999999999999999999999999999999999999999999999999978666667777777&
555555556666777778888886556556565555555555555555555555544433332322333333333444444444444444444555555555555556999999999999999999999999999999999999999999999999999999999977666677777777&
555555556666677777888889555567665555555555555555555555544433333322333333333444444444444444444555555555555555699999999999999999999999999999999999999999999999999999999977666667777777&
555555556666677777778877556566655555555555555555555555544433333222333333333444444444444444444555555555555555579999999989999999999999999999999999999999999999999999999977766688877777&
555555556666667777777776556666555555555555555555555555544433333333333333333444444444444444444455555555545555569999999999999999999999999999999999999999999999999999999977776799887777&
555555555666667777777776555665555555555555555555555555554433333323333333333444444444444444444445555555455555567999999999999999999999999999999999999999999999999999999977766778877777&
555555555666666777777766696665555555555555555555555555554433333323333333333444444444444444444445555554444555556999999999999999999999999999999999999999999999999999999989767777777777&
555555555666666777777766666765555555555555555555555555554433333333333333333444444444444444444445555544444455556999999999999999999999999999999999999999999999999999999978776777777777&
445555555666666777777777856666555555555555555555555555554433333333333333333444444444444444444445555544444455556999999999899999999999999999999999999999999999999999999989766777777777&
445555555666666777777777966665555555555555555555555555554443333333333333333444444444444444444445555554444555556999999999999999999999999999999999999999999999998999999977797777777777&
445555555566666677777777768665555555555555555555555555554443333333333333334444444444444444444445555557555555559999999999999999999999999999999999999999999999999999999977797777777777&
444555555566666777777776876665555555555555555555555555554443333333333333334444444444444444444445566555555555699999999999999999999999999999999999999999999999999999999977799777777777&
444555555566666777777876995666555555555555555555555555544443333333333333334444444444444444444445555555555898999999999999999999999999999999999999999999999999999999999997799766666777&
444555555566666777778899996866555555555555555555555555554443333333333333334444444444444444445565555555555999999999999999999999999999999999999999999999999999999999999997798766666666&
444555555566666777778899985665555555555555555555555555554443333333333333334444444444444444455665555555556999999999999999999999999999999999999999999999999999999999999997787766666666&
444555555566666777778888855656555555555555555555555555554443333333333333334444444444444445566666555556556999999999999999999999999999999999999999999999999999999999999997777776666666&
444555555566666777778888796655555555555555555555555555554443333333333333334444444444444555568766669988999999999999999999999999999999999999999999999999999999999999999999776766666666&
444555555566666777777888865556555555555555555555555555554443333333333333334444444444444555999866789969999999999999999999999999999999999999999999999999999999999999999997876666666666&
444555555566666777777777766575555555555555555555555555554443333333333333334444444444445569999799976555699999999999999999999999999999999999999999999999999999999999999998966666666666&
444555555566666677777777569555555555555555555655555555544443333333333333344444444444456999998999955555799999999999999999999999999999999999999999999999999999999999999998968566666666&
444455555566666677777788999755555555555555555555555555544444333333333333344444444444559999999999555556999999999999999999999999999999999999999999999999999999999999999999977666666666&
444455555566666677777777795655555555555555555555555555544444333333333333444444444445599999999965556689999999999999999999999999999999999999999999999999999999999999999999976666666666&
444455555566666677777777655555555555555555555555555555544444444443333334444444444455999999775555569799999999999999999999999999999999999999999999999999999999999999999999976666666666&
444455555566666677777777666855555555555555555555555555554444444444444444444444454456899996655555567999999999999999999999999999999999999999999999999999999999999999999999776666666666&
444455555566666677777777658555555555555555555555555555544444444444444444444444444567677765555545556999999999669999999999999999999999999999999979999999999999999999999997777566666666&
444455555566666677777777655565555555555565555555555555544444444444444444444444444589666655655544555699999996667999999999999999999999999999999998999999999999999999999997776666666666"
   char(3)=     &
"444455555566666677777887655655555555555555555555555555544444444444444444444444444599666667765444445569999955967999999999999999999999999999999999999999999999999999999997766666666666&
444555555566666677777899955565555555555555555555555555544444444444444444444444444596566799995544444455665445999999999999999999999999999999999999999999999999999999999997766666666666&
444555555566666777777888655665555555555555555555555555544444444444444444444444445596569999996544444455444444699999999999999999999999999999999999999999999999999999999997768666666666&
444555555566666777777787765965555555555555555555555555544444444444444444444444445677569999999644454444444454556999999999999999999999999999999999999999999999999999999997766666666666&
444555555566666777777777655765555555555555555555555555554444444555444444444444455665569999999655444444444444455999999999999999999999999999999999999999999999999999999997766677666666&
444555555566666777777777855565555555555555555555555555554444455987654444444444455665569999999965444444444444455799999999999999999999999999999999999999999999999999999977766687666666&
444555555566666777777777877555555555555555555555555555555445569999886444444444455655669999999995544444444444455699999999999999999999999999999999999999999999999999999877766666666666&
444555555566666777777776668655555555555555555555555555569666789999999844444444455655569999999999554444444444455589999999999999999999999999999999999999999999999999999877766666666666&
444555555566666777777876655655555555555555555555555555567777889999999754444444455555567999999999854444444444455569999999999999999999999999999999999999999999999999999877666766666666&
444555555566666777778889756655555555555555555555555555567888899999999754444444455655556669999999956444444444455569999999999999999999999999999999999999999999999999999877666766666666&
444555555566666777788899556655545555555555555555555555567889999999998764444444455655555555585598555944444444555567999999999999999999999999999999999999999999999999999877666766666666&
444555555566666777788899656555555555555555555555555555558999999999999865444444456855976555555555545555444444455557799999999999999999999999999999999999999999999999999777666766666666&
444555555566666777788899656755554555555555555555555555559999999999999865444444555655565554555457545555569755655456779999999998999999999999999999999999999999999999999777666666666666&
444555555566666777778886756655544555555555555555555555559999999999999996565444565655586554655445755555557555654446666999999997998999999999999999999999999999999999999777666766667777&
444555555566666777778887766665545555555555555555555555559999999999999999965444455555766555554444565598695434334444466679999977997999999999999999999999999999999999999777666666777777&
444555555566666777777888866555545555555555555555555555559999999999999999987545455655655575554444559566664333334444456667799777777999999999999999999999999999999999999777765667777777&
444555555566666777777889956655545555555555555555555555555899999999999999999555545655555555554444567556733333333444445667799777778999999999999999999999999999999999999877666677777777&
444555555566666677777788857755445555555555555555555555555689999999999999999865555655555555555644667955333333333344445566797797899999999999999999999999999999999999999877656677777777&
444555555566666677777777668655544455555555555555555555555678999999999999999966555555559555555443343333333333333344444556676799999999999999999999999999999999999999999777666777777777&
444555555566666677777776598655544555555555555555555555555678999999999999999966555565556555665444333333333333333334444455666699999899999999999999999999999999999999999877766888888888&
444555555566666677777766856555444455555555555555555555555678999999999999999966655555556555555544333333333333333334444455556679996699999999999999999999999999999999999797766888888888&
444555555566666677777766656555544455555565555555555555555678999999999999999976765555556555555444433333333333333333444455556667766669999999999999999999999999999999999877766998888888&
444555555566666677777777656555444555555555555555555555555578999999999999999999855555555567554444433333333333333333444445589866666666999999999999999999999999999999999897776999888888&
444555555566666677777777656545544555555555555555555555555578999999999999999999865555555695544444433333333333333333344445568886666666699999999999999999999999999999999997777999988888&
444555555566666677777788857555545555555555555555555555555578999999999999999999965555756998544444333333333333333333344444455776666666699999999999999999999999999999999977977999888888&
444555555566666777777789955555545555555555555555555555555678999999999999999999865565569995444444333333333333333333344444455987666666699999999999999999999999999999999887777998888888&
444555555566666777777777556655544555555555555555555555556789999999999999999999665569968655444444494333333333333333334444445677666666699999999999999999999999999999999799777788888888&
445555555666666777777776556555545555555555555555555555599899999999999999999999665667677555444444433333333333333333334444455797666666669999999999999999999999999999999778777778888888&
445555555666666777777776455655555455555555555555555555568999999999999999999677766787688755444444433333333333333333334444555598766666666999999999999999999999999999999988777777888888&
445555555666667777777776555555555555555555555555555555787999999999999999996666666998999895444444434333233333333333334444555567766666666699999999989999999999999999999997777777788888&
455555555666667777788887555655555554455555555555555556899999999999999999975565666999999864444444433333233333333333334444455567766666666679999999879999999999999999999997777777777777&
555555555666667777788899555655555554445555555556555566999999999999999999996556666799999854444444333332233333333333334444455557778666666667999999779999999999999999999997777777777777&
555555555666667777888899865755555554445555555566655579999999999999999999976666667999999654444444333332223333333333334444445558789876766666989999777999999999999999999997775988777777&
555555555666677777888999955655555555545555555666655589999999999999999999999998667999999554444444333332223333333333334444445555667786776666789999977999999999999999999997776887777777&
555555556666677777888899559555555555445555555666655699999999999999999999999999777999998554444443333332223333333333334444445555566666777777899999978999999999999999999997777777777777&
555555556666677777888899666555555555445555556666655899999999999999999999999996667999997554444443333332222333333333333444445555566667977778999999878999998999999999999987788777777777"
   char(4)=     &
"555555556666677777888888556555555554545555556666666699999999999999999999999844445699987554444443333322232333333333333444445555556666777777977977879999999999999999999978788777777777&
555555556666677777888879756555555544545555566666665899999999999999999999886544445699965554444433333322222333333333333344444555566666787776677977778999999999999999999977777777777777&
555555556666677777888998566555555554455555566687666789999999999999999996644444445798555544444443333322222223333333333344444555556666677777787786778999999999999999999977777777777777&
555555566666677777888899586555555555555555566666666689999999999999999995333444459866555544444433333322222223333333333344444555556666677776666666667779999999999999999977777777777777&
555555566666677777788757766555555555555555566666676678999999999999999853433444457555755444444433334322222223333333333344444555555666667777666666668899999999999999999977777777777777&
555555566666677777778769856555555555555555566666666677899999999999997563343444456555854554444433333322222222333333333344444555555666666677666666667699999999999999999977777677777777&
555555666666677777778898955555555555555555566666666565699888999999995733433444467655754644444433333322222222333333333344444555555666666677666666666779999999999999999977877777777777&
555555666666777777777778556665555555555555566666665555556778899998666433433344454455555444444333343322222222333333333344444555555666666666666666666678999999999999999977777777777766&
555556666666777777777785655665555555555555566666665555555667789996556333333344555444554444444333333322222222333333333334444555555666666666666666666679999999999999999977777777666666&
555566666667777777777667556665555555555555566666666555555555676554443333333344944444444444444335333322222222333333333334444555555666666666666666666679999999999999989878776666666666&
555666666667777777777666555665555555555555566666665555555544444444443333333444444444544444444333333322222222233333333334444555555666666666667776667679999999999999879777776666666666&
666666666677777777788866566655555555555555566666655555555554444444443333333444444454444444444333333322222222233333333334445555555566666666677777888777899999999999888777776666666666&
666666666777777777888957695655555555555555566666655555555554444444443333333344444455444444444433333322222222222233333334444555555566666666677999999877789999999999877777786666666666&
666666667777777777888856766655555555555555566666555555555554444444433333333444444554444444444333333322222222232233333334444555555566666666667899999977779999999999877777875666666666&
666666677777777777888966566655555555555555566666555555555554444444333443333444445574444444444333333322222222222233333334444555555566666666667779999997789999999999877777876666666666&
666666777777777777777566686755555555555555566666555555555554444444334333333444445544444444444333333322222222223223333334444555555566666666667778999997889999999999777779776666666666&
666667777777888887888766766665555555555555566665555555555554444444333333333444446544444444444433333322222222222233333334444555555566666666666777999999799999999999776777776666666666&
666677777788888887789965666665555555555555666666555555555554444444333444434444477444444444444433333322222222222233333334444555555566666666666667899999899999999998776677776666666666&
667777777888888887765676566665555555555555666665555555555554444444333344444444444444444444444433333322222222222223333334444555555566666666666666779989999999999998776777766666666666&
777777778888969877765666666755555555555556666666555555555544444444333454444444444444444444444443333322222222222333333334444555555566666666666666677789999999999997766667876666666666&
777777788888678777765566558655555555555556666666555555555544444444334444444444444444444444444433333322222222222233333333444455555566666666666666677779999999999997667669976666666666&
777777788889977777765566656855555555555666666665555555555544444444434444444444444443444444444443333324222222222333333333444455555556666666666666677677999999999997666666786666666666&
777777888888779877765566597655555555555656667665555555555554444444464644444443444443444444444443333323222222222233333333444455555556666666666666776667999999999987667676787766666666&
777778888999999778856566597555565555555556669665555555555544444444464444464343444443444444444443333332222222222333333333444555555556666666666666766667999999999976666667767766666666&
777778888999978769955566696655555555555555699965555555555544444444444444443333344433444444444443333332222222222333333333444555555556666666666666666667899999989987666766786666666666&
777778888999877799955555587555555555566555589985555555555544444444444444433333333333444444544444333332222222223333333333444555555556666666666766666667999999999986666766777776666666&
777788888999997765557455556555555555555555569996555555555544444444444444433333333333444444554444333332222222222333333333444455555556666666666666666667999999999987666786977776666666&
777788888899997766555555558555555555555555556799755555555544444444444444333333333334444445554444333332222222223333333334444455555556666666666666666666799999999987667666777777666666&
777888888889998766555555556555555555555555556698875555575544444444444333333333333334444445554444333332222222222233333333444455555556666666666666666666799999999987666666777777666666&
777888888888699665555555556555555555555555556668766555655444444444333333333333333334444455554444333332222222223333333334444455555555666666666666666666799999999977766566777777666666&
778888888888699965555555556555555555555555556666766776755444444443333333333333333334444455554444333332222222333333333333444455555556666666666776666666789999999977666667777777666666&
888888888888699775555555565555555555555555556666776667555444444433333443333333333334444455544444433332222222233333333333444455555556666666666666666666679999999977666677777776666666&
888888889999999665555555565555555555555555556666676665555444444333333443333333333334444445544444433332222222233333333334444455555556666666666766666666679999999987666666777776666666&
888888889999999795555559665655555555555555566666666665554444444333333444843333333334444445554444433333222222233333333333444455555555666666666666666666679999999977666667777766666666&
888888899999999765555556665555555555555555666666555665555444443333334444673333333344444455554444433333222223333333333333444455555555666666666666666666679999999877665667777666666666&
888888899999999765555578665555555555555555666666655555555444443333334444493333333344444455554444433333222222333333333333444445555555666666666666666666678889999778766766666666666666"
   char(5)=     &
"888888899999999965555559665555555555555555566666655555554444443333334444443333333344444455554444433333222233333333333333444445555555666666666666666666677889999779776666666666666666&
888888899999997866555568655555555555555555566666555555544444443333334444433333333344444455554444433333222223333333333333444445555555666666666666666666677779999779766668766666666666&
888888899999976855595566655555555555555555566666555554444444443333344444333333333344444455554444433333222233333333333333444445555555566666666666666666677779999677766666666666666666&
888888899999989955845558665555555555555555666666555544444444443333344444333333333344444455555444443333322233333333333333444455555555666666666666666666777778797777766666666666666666&
888888889999999956555556655555555555555656666665555544444444433333344444333333333344444455555444443333322333333333333333444455555555666666666666666667777779997667666666666666666666&
888888889999999655555566665555555555556666666665555444444444433333344444333333333344444455554444443333333333333333333333444445555555666666666666666667778789987666666656666666666666&
778888888999969955555667565555555555555656666655555444444444333333344443333333333344444455555444443333322333333333333333444445555555666666666676667777878789977666766666666666666666&
777888888999999555656665765555575555555666666555555444444444333333344333333333333444444455555444443333333333333333333333444445555555555666666666667777979789977667666566666666666666&
777788888999999565556655766555555555555566666555554444444444333333333333333333333444444455555444443333333333333333333333344444555555656666666667667778987979977677665666566666666666&
777788888999969655555669565555555555555566666555554444444433333333333333333333333444444455555444443333333333333333343333444444555555555666666667777778988978877777776656656666666666&
777778888899969655686567666555555555555566665555554444443333333333333333333333333444444455555444443333333333333333333333344444555555555666666667777777888789887776766666666666666666&
777777888889996855666558666555555555555566665555554444333333333333333322233333333444444455555544443333333333333333333333344444555555555666666676777779898877877877666555666666666655&
777777788889996985556659666555557555555666655555554444333333333333333222222333333444444455555544443333333333333333333333344444555555555666666666777778989889977787766655666666665555&
777777778888998955697658556555555555555666655555544444333333333333332222222233333444444455555544444333333333333333333333344444555555555666666667777779999999879777765655676666655555&
777777777776999965557555556655555555555566665555544443333333333333332222222233333444444455555544444333333333333333333333344444555555555666666667777779999989979877765555556666555555&
777777777776899955665655655555555555555566655555544443333333333333322222222233334444444455555544444333333333333334333333344444555555555566666667777789999999999877765665655655555555&
777777777776967985566859666555555555555556655555544443333333333333222222222233334444444455555544444333333333333333333333344444555555555566666667777789999999999877765555555555555555&
667777777788966975566585865565555555555556555555544443333333333332222222222333334444444455555544444333333333333333333333344444455555555566666666787889999999999977765555555555555555&
666777777788976595566569555655555555555555555555544443333333333222222222222333334444444455555544444333333333333333333333344444455555555666666666777799999999999987765655555555555555&
666677777788868685656655555555555555555555555555544443333333332222222222222333334444444455555544444333333333333333333333344444455555555666666666777799999999999977655555555555555555&
666667777778867655568565855555555555555555555555544443333333332222222222222333334444444455555554444433333333333333333333334444455555555666666666779799999999999997655556555555555555&
666667777777799556556586585655555555555555555555544443333333322222222222223333334444444455555554444433333333333333333333334444455555555666666666779899999999999997655555455555555555&
666666777777766655555559655555555555555555555555544443333333322222222222223333334444444455555554444433333333333333333333334444455555556666666666777999999999999997655555555555555555&
666666777777776655555958975555555555555555555555444443333333322222222222223333344444444455555554444433333333334333333333334444455555555666666666677999999999999997655555555555555555&
666666677778896655655659755655555555555555555555444443333333222222222222223333344444444455555544444433333333333333333333334444455555555666666666677799999999999998655555955555555555&
666666677778897655655769597555555555555555555555444443333333222222222222233333344444444455555544444443333333333333333333334444455555556566666666679798999999999997655555655555555555&
666666667777886665659578675555555555555555555555444443333333222222222222233333344444444455555544444443333333333333333333334444445555555666666666667789999999999997655555655555555555&
666666666777769665555659655555555555555555555555444443333332222222222223333333444444444455555554444443333333333333333333333444445555555666666666667787999999999997655555555555555555&
666666666666659665555566775755555555555555555555444443333332222222222223363333444444444455555554444443333333333333333333333444445555555566666666667778999999999997657556555665555555&
556666666666669665555569675555555555555555555555444443333333222222222233333334444444444455555555444444333333333333333333333444445555555566666666666777999999999996555555555655555555&
555666666666666665855656755655555555555555555554444443333332222222222233633334444444444455555555444444333333333333333333334444445555555566666666666777999999999996555555555555555555&
555566666666666665655556886557555555555555555554444443333332222222222233333334444444444455555555444444333333333333333333333444445555555666666666666677899999999996555555555555555555&
555566666666666965565557596555555555555555555554444443333322222222222233333344444444444455555555444444433333333333333333333444445555555666666666666677799999999986555555655555555555&
555566666667776985555556655555555555555555555554444443333322222222222233334344444444444455555555444444433333333333333333333444445555555566666666666677799999999976555555555555555555&
555556666677789985555555756555555555555555555554444443333322222222222223345344444444444455555555444444443333333333333333333444445555555566666666666677999999999976555755555555555555&
555556666677789965655555955555555555555555555554444443333322223222222223333344444444444455555555444444443333333333333333333444444555555566666667666667999999999976555565555555555555"
   char(6)=     &
"555556666677777665555655559755575555555555555454444443333222222222222223343444444544444455555555444444443333333333333333333444444555555665666666666667999999999976555555555555555555&
555556666677777666555658657555555555555555555544444443333222222222222223333444444544444455555555444444444333333333333333333444444555555566666666666667999999999976555555555555555555&
555556666677777669555565555555555555555555555444444443333222222222222223333444445544444455555555444444444333333333333333333444444555555566666666666667999999999976555555555555555555&
555556666667777965566558666555555555555555554444444443333322222222222233333444455544444455555555444444444333333333333333333444444555555665666666666667999999999976555555555555555555&
555556666667777665695556567555555555555555554444444443333222222222222223333444455444444455555555544444444333333333333333333444444455555666666666666679999999999986555655555555555555&
555556666667777865555555668555555555555555554444444443333222222222222223334444454444444455555555544444444433333333333333333344444455555556666666666679999999999975555555555555555555&
555556666667777766855567765555555555555555554444444443333222222222222223334444444444444455555555444444444333333333333333334444444455555556666666666779999999999985555555555555555555&
555556666667777676658595855555555555555565554444444443333222222222222223334444444444444455555555544444444433333333333333333444444455555556666666667799999999999986555555555555555555&
555556666677777666855666885555555555555555554444444443333222222222223233334444444444444455555555544444444433333333333333333344444455555555666666677899999999999986555555555555555555&
555556666677777676655566655555555555555555554444444443333222222222222233334444444444444455555555544444444443333333333333333344444455555555566666777899999999999986565555555555555555&
555566666677778895555556656555555555555555544444444443333222222222222233334444444444444455555555544444444443333333333333333344444455555555666666789899999999999976556555555555555555&
555566666777788996655576655555555555555555544444444443333222222222222233344444444444444455555555544444444443333333333333333344444555555555666679889999999999999976565555556666666666&
555566666777888996555666665555555555555555544444444443333222222222222233344444444444444455555555544444444443333333333333333344444555555555666788899997999999999986556555566666666666&
555566666777888996565657656555555555555555544444444443333222222222222233344444444444444455555555544444444443333333333333333444445555555555666778899999999999999996555656666666666666&
555566666777888997695666655555555555555555544444444443333222222222222233344444444444444555555555544444444444333333333333333444455555555555667779999999999999999996595556666666666666&
555566666777788996555556655555555555555555554444444443333222222222222233344444444444444455555555544444444444333333333333333444555555555556667799999999999999999996555566666666666666&
555566666777788867655666655555555555555555554444444443333222222222222233344444444444444555555555544444444444333333333333334444555556665556679988999999999999999975555666666666666666&
555566666777777779655565755555555555555555554444444444333222222222222233344444444444444555555555444444444444333333333333344445555666666666799999999999999999999966655666666666666666&
555666666777777766655555555555555555555555554444444444333222222222222233344444444444444555555555444444444444333333333333344455566666666666999999999999999999999966965566777776666666&
555666666777777897555566555555555555555555544444444444333222222222222333344444444444444555555555444444444444433333333333444555666677777779888999999999999999999966995567777777766666&
555666666777777787655565555555555555555555544444444444333222222122222233444444444444444555555555444444444444433333333333445556677888888999999999999999999999999969996767777777777776&
555666666777777766555565555555555555555555554444444444333222222111222233344444444444444555555555444444444444433333333333445566799999999999998999999999999997999969999568887777777777&
555666666777777767555555555555555555555555554544444444333222221111222233444444444444444555555555444444444444433333333334455667899999999999999999999999999999799969998599988777777777&
555666666777777777855566555555555555555555544444444444333222221111222233444444444444444555555555444444444444443333333444455788999999999999999989999999999999999668996699987777777777&
555666667777778887855586555555555555555555544444444444333222221111222233444444444444444555555555444444444444443333334444456789999999999999999999999999999999999969996898887777777777&
556666667777888878655558555555555555555555544444444444333222221111222233444444444444444555555555444444444444443333344444456699999999999999999999999999999999999668896695777777777777&
556666667777888997655555555555555555555555544444444444333222221111222333444444444444444555555555444444444444443334444444556899999999999999999999999999999999999679996886777777777777&
556666667778889997655585655555555555555555544444444444333222221111222333444444444444444555555555444444444444444344444555589999999999999999999999999999999999999998995997888877777777&
556666667778889999655955555555555555555555444444444444433222222111222333444444444444445555555555444444444444444444445557899999999999999999999999999999999999999998995999888888877777&
555666667778899997655555555555555555555555544444444444433222222111222333444444444444445555555555444444444444444444445667899999999999999999999999999999999999999969967999678888888777&
555666667778899997655565555555555555555555544444444444433222222212222333444444444444445555555555444444444444444444457777799999999999999999999999999999999999998969969999688888888888&
555666667778889996855555555755555555555555444444444444433222222212222333444444444444455555555555444444444444444444567778999999999999999999999999999999999999999999959999999888888888&
555566667777889996755576555555555555555555444444444444433322222222222333444444444444555555555554444455444444444455678699999999999999999999999999999999999999999999959999999988888888&
555566666777788896655555555555555555555554444444444444433322222222222333444444444444555555555554444555544444444556666999999999999999999999999999999999998999999999966999999998888888&
555556666677777566855559555555555555555544444444444444433322222222222333444444444445555555555554444555544444444558667999999999999999999999999999999999999999996999955999999998888888&
555556666667777687655655555555555555555544444444444444433322222222222333444444444445555555555554445555544444445555699999999999999999999999999999999999999999999999866999999988888888"
   char(7)=     &
"555555666666777669656555555555555555555554444444444444433322222222222334444444444445555555555554445555544444555555999999999999999999999999999999999999999999999999966999998888888888&
555555666666677897655555555555555555555444444444444444433322222222222334444444444455555555555554455555544444555659999999999999999999999999999999999999999999999999996995778888888888&
555555566666666699665565555555555555555444444444444444443322222222222334444444444455555555555554455555544445567899999999999999999999999999999999999999989999999999996999667888888888&
555555566666666676955955555555555555555444444444444444443332222222222334444444444455555555555554455555554445589999999999999999999999999999999999999999999999997999686696788888888888&
555555556666667799955576555555555555555444444444444444443332222222222334444444444555555555555554455555554445899999999999999999999999999999999999999999999899896996656696999888888888&
555555556666666666865596555555555555554444444444444444443332222222222334444444444555555555555554455555554455999999999999999999999999999999999999999999899999996996666866999988888888&
555555555666666667855575554555555555544444444444444444443332222222223334444444444555555555555554455555555556999999999999999999999999999999999999999999999999996965996966999988888888&
555555555666666778955598555555555555544444444444444444443332222222223334444444444555555555555554455555555558999999999999999999999999999999999999999999999999997696996896999888888888&
555555555666666777755595655555555555544444444444444444443332222222223334444444445555555555555555555555555568999999999999999999999999999999999999999999899999997668996895578888888888&
455555555566666777856596555555555555544444444444444444444333222222223334444444455555555555555555555555555578999999999999999999999999999999999999999999999999998969996996777888888888&
445555555566666777665558555555555555544444444444444444444333222222223334444454455555555555555555555555555578999966799999999999999999999999999999999999999998999969997976667788888888&
445555555566666677865555644555555555444444444444444444444333222222233344444555555555555555555555555555565689985444456699999999999999999999999999999999999998999986766979766788888888&
444555555566666666965555545555555555444444444444444444444333322222333344444555555555555555555555555555666689954444445589999999999999999999999999999999999999998999988988779888888888&
444555555566666667765555555555555555444444444444444444444333322222333344445555555555555555555555555655566688655444444569999999999999999999999999999997999999998999986998699988888888&
444555555566666666985956554555555555444444444444444444444433333323333344445555555555555556655555555655555689755444444569999999999999999999999999999997689999899999987699699988888888&
444555555566666666655777554455555554444444444444444444444433333333333344445555555555555666655555556665556899955544444569999999999999999999999999999997669998999996676897999998888888&
445555555566666666765955554455555554444444444444444444444443333333333344455555555555555667655555556666558999965544444579999999999999999999999999999976667988889866666999999788888888&
445555555566666666755755544555555554444444444444444444444443333333333444455555555555555666655555556666569999999644444579999999999999999997999999999876666888899966966869999789988888&
455555555566666666765758545555555555444444444444444444444443333333333444455555555555555566555555556666599999999654444569999999999999999997999999999766666699999769966969999999998888&
555555555666666665765678545555555554444444444444444444444443333333333444555555555555555566555555556666688999999954444558999999999999999996999999999766666698999799978897997999998888&
555555555666666677765659544555555554444446444444444444444443333333334444555555555555555666555555555666688744499854444556999999999999669997799999999666666778877698999899797999988888&
555555556666667777765665544555555554444444444444444444444444333333334444555555555555555666555555555566998744444544444556999999999999676776799999997666666786996699999999998968888888&
555555556666677777656665544555555544444444444444444444444444433333344444555555555555666666555555555599999744444444444557999999999999999787999999997666666999899998987998997867888888&
555555566666777777668557644555555554444444444454444444444444444334444444555555556666666666555555555699999744444444444557999999999999999999999999996666666996899998997999997888888888&
555555566667777767666655544555565544444544444554444445555444444444444445555555566666666666555555555666998644444494445569999999999999998699999999987666669696999999989999999867788888&
555555566667778997666555544555555545444555555555454555555444444444444445555556666666776666655555555544445554444794656999999999999999976699999999997677779796799999999999999867778888&
555555566667778897666655754555555545555555555555555555555544444444444455555666666677777766655555565544444354444584889999999999999999996699999999977777776767797899997999999887778888&
555555566667778889676655854555555555555555555555555555555544444444444455555666666778999997655566666544444454444494489996669999999999999999999999887988777667777999896999999867778888&
555555666667777887766755554555555555555555566555555555555554444444444455556666667899999999965566667644444444333794444444456999999999879999999999989687777667768799797799999877888888&
555555666667777777767655854555555555555666666655555555555555555444444555566667778999999999999556668744444444434687785444445799999999979999999999987779777777778989997789998888888888&
555555666667777777766655554555555555566666666666666666655555555555555555566678999999999999999887688444444444436677547344445699999999979999999999999799997987777798877777899888888888&
555555666667777776766655955555555555566667777666666666666555555555555555667899999999999999999999999544444444335477443344444589999999979999999999999999998687897798767776688888888888&
555555666667777889776655955555555555667788777776666666666655555555555555667999999999999999999999999995444444334345433334444459799999999999999998999999898798799998767778899888888888&
555555666667777789666665855555555555677878888777766677766666655555555556679999999999999999999999999996544444534343333333444445667999999999999999999998997799779997667677899888888888&
555555666666777777665665555455555556779999998878988888776666666655555556679999999999999899999999999995544444633343333333444444566799999999999999999999998699978998666777999888888888&
555555666666777777666665565455555556789999999999989999977666666666555566699999999999999999999999999999544444753433333333444444456679999999999999999999997699989999666677778868888888"
   char(8)=     &
"555556666666777777666666565455555558899998969999979999998799776666666666899999999999999999999999999999744445543933333333344444456679999999999999999999976799999985666677777889999999&
555556666666777777666766575445555568799999999999999999999999999998976777999999999999999999999999999997644444443333333333344444456679899999999999999999976999988996666677776999999999&
555556666666777777666776555445555579899999999999999999999999999999999999997999999999999999999999999999554444434333333333344444456677779999999999899997767999998986666679969999999999&
555566666667777777666666655444555677889799999999999899999999999999999999999999999999999999999999999995555444433333333333344444456677779999999999999996779999899986666699977999999999&
555666666677777777666666655444555577777789989999999999999999999999999999999999999999999999999999999965555444433333333333344444455668779999999999999999778999999866666699977999999999&
556666666777777777766676965544555577777778877999999999999999999999999999999999999999999999999999999995555444533333333333344444455567778999999989999997777886997666666699867999999999&
666666666777777777776666665544455558777777877999999999999999999999999999999999999999999999999999999955555444433333333333344444455566799999999999999998767896976666666688878999999999&
666666667777777777766666666544455556677777777777799999999999999999999999999999999999999998999999999966655444533333333333344444455566779999999989999998667998886666666678769999999999&
666666677777888877766666666545555556677777777778899999999999999999999999999999999999999998999999999997655445433333333333344444455556678999799999999999776668866666666677889999999999&
666666677778888887766666666645545555677777777777899999999999999999999999999999999999999999999999999996555444333333233333334444455556667997789999999979766666766666666677889999999999&
666666777788899977666666666655545555677777777777777999999999999999999999999999999999999989999999999996655554333333223333334444455556667989779999999988766666866666666678889978999999&
666666777788899955665566785955545556677777777787777999999999999999999999999999999999999999999999999966554444333333333333334444455556667797779999998786666666666666666678889978899999&
666667777888899894545857766665554556668776666678777999999999999999999999999999999999999999999999999555544444333333333333334444455555667777779999988866666666666666666688888888899999&
666667777888888695556777967665555555579766666667777899999999999999999999999999999999999999999999995555554443333333323333334444455555666777877999977666666677666666666988888888899999&
666667777888998547666777768665565555566765666666877799999999999999999999999999999999999999999999965555554443333333333333334444455555666667997999976666666667666666676899998888899999&
666667777888999997567777655565555555556665666666677779999999999999999999999999999999999999999999755555554443333333333333334444445555666667999999766666666666776667777999999888999999&
666677777888999695567977666565555555555555666666667778999999999999999999999999999999999999999999765555544443333333333333334444445555666669977999666666666778777779799999999888999999&
666677777788888994456566575565555555555555666666666777899999999999999999999999999999999999999999765555544433333333333333334444445555666669986877666666677777777779999999999888999999&
666677777778776999766655556555655555555556666666666667799999999999999999999999999999999999999999765555444333333333333333334444445555666678778766666666677777777999999999999878999999&
666677777777746999567655455955655555555556666666666555679999999999999999999999999999999999999999765554443333333333333333334444445555666666766666666666677777888997999999999999999999&
666677777777758999887899955865665555555556666666666555557899999999999999999999999999999999999998655554443333333333333333334444445555666666666666666666777797898798999999999979999999&
666677777788898999987759555555565555555556666666666555555679999999999999999999999999999999999995555544433333333333333333334444445556666666666666666666667979999999999999999799999999&
666677777888667899957969654555665555555556666666666555555556799999999999999999999999999999999854555544433333333333333333334444455556676666666666666666679999999999999999999989999999&
666677777889956788555998455565666555555556666666666555555445579899999999999999999999999999996444555544433333333333333333334444555556666666666666666666679999999999999999999969999999&
666677777888864676566566565556666555555556666666666555555444455569999999999999999999999999964444555444433333333333333333334444555556666666666666666666699999999999999999999999999999&
666677777888655666565665555766666555555566666666666555555444444556999999999999999999999998544445555444433333333333333333334444555555566666666666666666799999999999999999999989999999&
666677777889956677775665655576666555565556666666666555554444444456999999999999999999999995544444554444443333333333333333334444555555556666666666666666799999999999999999999989999999&
666667777788855678898555956566668555565566666666666555554444444444699999999999999999999995444444554444443333333333333333334444555555556666666666666666799999999999999999999889999999&
666667777777755669669555666565666655565556666666666555554444444444599999999999999999999954444444544444433333333333333333334444555555556666666666666666689999999999999999999888999999&
666666777777675678595656665555676655665556666666666555554444444444599999999999999999999744444444444444433333333333333333334444555555555566666666666666679999999999999999999868889999&
666666777777795667874966665555666555666556666666665555554444444444569999999999999999999644444444444444433333333333333333334444555555555566666666666666666899999999999999999998888899&
666666677788995967865966566556566665567666666666665555544444444444456999999999999999999644444444445444443333333333333333334444555555555566666666666666666679999999999999999868888888&
666666677778766325666855667565566665777666666666665555544444434444444466999999999999998544444444454444443333333333333333334444455555555556666666666666666669999999999999999877888888&
666666667777765594588655556555566666776666666666655555544444434334344445544349999999995444444444444444443333333333333333334444555555555656666666666666666667899999999999999877788888&
666666666777675545569555655669666666666766666666655555544444433333334444443334999999974444444444444444443333333333333333334444555555555666666666666666666676899999999999999876788888&
666666666666676678577856655585556667666666666666665555544444433333333433333333399998843444444444444444444333333333333333334444455555555566666666666666666676899999999999999957788888"
   char(9)=     &
"666666666666666555546556666555656666666666666666666555544444433333333433333333336777644444444444444444444333333333333333334444455555555666666666666666666667899999999999999998888888&
566666666667797655556556655556666665666666666666666555544444333333333333333333333343344444444444444444444433333333333333334444455555555666666666666666666666999999999999999997888888&
556666666666767995565866655587576655566666666666665555444444333333333333333333333333344444444444444444444444333333333333334444455555555666666666666666666666689999999999999999999999&
555666666666766995565596655555666655556666666666665555444443333333333333332233333333444444444444444444444444444443333333334444455555555566666666666666666666769999999999999699999999&
555666666666777679556556655565756555556666666666665555444443333333333333222223333333444445444444444444444444444443333333334444455555555566666666666666666666669999999999999899999999&
555566666666666655668556655555555555566666666666655555444443333333333332222222333333444445544444444444444444444444333333334444455555555566666666666666666666669999999999999999999999&
555566666667778555665556555576555555566666666666665555444433333333333332222222333333444445544444444444444444444444433333334444455555555566666666666666666666668999999999999998999999&
555566666677778559655556655555655765666665666666655555444433333333333322222222333333444445544444444444444444444444433333344444456555555566666666666666666666668999999999999999999999&
555566666677776968555556668555555666666666666666655555444433333333333222222222333334444445544444444444444444444444443333344444455555555566666666666666666666687996999999999999999999&
555566666777789976556566655555566656666665666666665555444433333333332222222222333334444445544444544444444444444444443333344444455555555666666666666666666668687999999999999998999999&
555566666777788666565556655556766666666666666666655555544433333333332222222222333334444445544444554545445555444444443333344444455555555666666666666666666667667978999999999896888888&
555566666777888996666556665596667666666656656666665555544433333333322222222223333334444445554444554455555555554444444333344444455555555666666666666666666777767979999999999998888888&
555566666777889996565665665556666656666655566666665555544433333333322222222223333344444455544444555555555555555544444333344444445555555666666666666666666777767799999996999997788888&
555556666777888996966666665955666666666666666666665555444333333333322222222223333344444455544444555556655555555554444443444444445555555666666666666666666788766799999999999997788888&
555556666777788886666656665555686656666665565566665555544333333333222222222233333344444555554455555567755556666555444444444444445555556666666666666666666799666766999999999997788888&
555556666677777766666666656555678666666665555566665555544333333333222222222233333344445555554455555565566666666655444444444444445555556666666666666666666799666766689999999877888888&
555556666677777766666666666555665556666666555566666555444333333333222222223333333344445555554455555555666666677665444444444444445555556666666666666666666999766666669968697998888888&
555555666667777776666665655556666566666655555566666555444333333333222222333333333444445555554455555566676667777765544444444444445555556666666666666666666999766676667767777898888888&
555555666667777776666666666655766566666655555556666555544333333333222223333333333444455555554455555567778777779876554444444444445555555666666666666666666799766666686866579999888888&
555555666666777778666566656655565556666555555556666555444333333333222333333333333444455555554455556679999998899998654454445444445555555666666666666666666799766666697666678999888888&
555555566666777788966665666655566565666655555556666555444333333332223333333333333444455555554455555689999999999999855544444444445555556666666666666666666799966666696666666957888888&
555555566666777778766656666655765555666555555556666555444333333333233333333333333444455555554455566799999999999999875544444444445555555666666666666666666699766666666666577998887777&
555555566666777778966666566655566755566555555556666555444333333333323333333333333444455555554555578999999999999999987754444444445555555666666666666666666677666666676667676967777777&
555555556666677777695666666655576556556655555556666555444333333333333333333333333444455555554555799999999999999999998765544444455555555666666666666666666677666666668666666967777777&
555555556666677778895556556665566585565655555566666655444333333333333333333333334444455555554555699999999999999999998885554444555555555666666666666666666666666666666667666667777777&
555555556666677778896566666675566555555655555556666655444333333333333333344333334444455555554555899999999999999999999876654444555555656666666777666666666776666666666666667667777777&
555555555666667778896566656565556555555655555555666655444333333333333333444443334444455555554557899999999999999999999987766444557666666666666998766666666776666666666666667667777777&
555555555666667777778656666565556555555555555555666655444333333333333333444444334444455555554568999999999999999999999988776544589999876566666799767666666676666666666666666667777777&
555555555666666777766666666565556555555556555555566655444333333333333334444444344444455555554578999999999999999999999998877644599999876666666799977876666676666666666666667698777777&
445555555566666677766666666655576555555555555555565655444333333333333334444444444444555555554578999999999999999999999999888885799999975666677799977876666766666666666676676667777777&
444555555566666667766566666655576567555555555555666655544433333333333344444444444444555555544568999999999999999999999999988999999999975666677887888876666766666666666667676646677777&
444555555566666667777666666655556555555555555555666655544433333333333344444444444445555555554568999999999999999999999999988885689999965667779999899986666766666666666667766766677777&
444455555556666667779666666565556555555555555555666655544433333333333444444444444445555555555569999999999999999999999999988876689999976667879998999997667766666666666666766666667777&
444455555556666666665569666665556655555555555555666655544443333333334444444444444455555555555569999999999999999999999999998875678999966679979999998977666766666666666667766666677777&
444455555555666666666566866565556655555555555555566655544443333333334444445444444455555555555569999999999999999999999999998875568999997899999999977777766766666666666667667666677777&
444445555555666666666676965595555655555555555555566655544444333333334444555444444555555555555568999999999999999999999999998876557899999999977999877766666666666666666667765667777777"

! (1,1) => (0.5E,89.5S); (360,180) => (359.E,89.5N)
   do k = 0,9
     read(char(k),'(36(180i1))') (ipar(i,:),i=(k*36+1),(k+1)*36)
   end do

   i=max(1.,min(360.,deglon+1.))
   j=max(-89.5,min(89.5,deglat))+91.
   kd_par = exp((float(ipar(i,j))-aa)/bb)
   return
   end function kd_par
