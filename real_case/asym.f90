!==============================================================================
! Diagnosis of Asymmetric Secondary Circulations
! in WRF-Simulated Typhoon Francisco (2013) Using the UASE Framework
!
! Authors: Ruicong Qin and Zhanhong Ma
!
! Description:
!   This program diagnoses the asymmetric secondary circulations and
!   associated tangential wind tendencies in Typhoon Francisco (2013)
!   using atmospheric fields derived from a simulation conducted with
!   the Weather Research and Forecasting (WRF) model.
!
!   The analysis focuses on azimuthal wavenumber-1 perturbations.
!   Based on a previously constructed gradient wind-balanced reference
!   state, the UASE framework is employed to separately diagnose the
!   secondary circulations associated with internal unbalanced processes
!   and external forcing.
!
!   Four individual contributions are considered:
!     (1) Asymmetric pressure perturbations;
!     (2) Asymmetric potential temperature perturbations;
!     (3) Asymmetric momentum forcing;
!     (4) Asymmetric diabatic heating.
!
!   The balanced secondary circulation is read from previously
!   calculated results obtained using the Holton formulation of
!   the Sawyer-Eliassen equation.
!
! Main procedures:
!   1. Read and temporally average the azimuthally averaged WRF data
!      and the Fourier-decomposed atmospheric fields.
!   2. Extract the azimuthal wavenumber-1 components of pressure,
!      potential temperature, diabatic heating, and momentum forcing.
!   3. Read the previously constructed gradient wind-balanced
!      reference state and balanced secondary circulation.
!   4. Construct the coefficients of the UASE streamfunction equation
!      and apply coefficient regularization.
!   5. Calculate the forcing terms associated with asymmetric
!      internal processes and external forcing.
!   6. Solve the streamfunction equation separately for each forcing
!      term at each azimuthal grid point.
!   7. Calculate the induced radial and vertical velocities and
!      their associated contributions to tangential wind tendencies.
!
! Output files:
!   asymXXX_in.dat
!       Asymmetric secondary circulations and associated tangential
!       wind tendencies induced by internal unbalanced processes.
!
!       Record 1 - Pressure-induced radial velocity (m/s)
!       Record 2 - Pressure-induced vertical velocity (m/s)
!       Record 3 - Pressure-induced tangential wind tendency (m/s^2)
!       Record 4 - Potential temperature-induced radial velocity (m/s)
!       Record 5 - Potential temperature-induced vertical velocity (m/s)
!       Record 6 - Potential temperature-induced tangential wind
!                  tendency (m/s^2)
!
!   asymXXX_ex.dat
!       Asymmetric secondary circulations and associated tangential
!       wind tendencies induced by external forcing.
!
!       Record 1 - Asymmetric diabatic heating (K/s)
!       Record 2 - Asymmetric momentum forcing (m/s^2)
!       Record 3 - Momentum forcing-induced radial velocity (m/s)
!       Record 4 - Momentum forcing-induced vertical velocity (m/s)
!       Record 5 - Momentum forcing-induced tangential wind
!                  tendency (m/s^2)
!       Record 6 - Diabatic heating-induced radial velocity (m/s)
!       Record 7 - Diabatic heating-induced vertical velocity (m/s)
!       Record 8 - Diabatic heating-induced tangential wind
!                  tendency (m/s^2)
!
!   XXX denotes the azimuthal grid index, ranging from 001 to 360.
!   Each output record contains a two-dimensional radial-height field.
!
! Computational configuration:
!   Radial domain         : 0-300 km
!   Vertical domain       : 0-20 km
!   Radial grid spacing   : 3 km
!   Vertical grid spacing : 0.5 km
!   Azimuthal grid spacing: 1 degree
!   Radial grid points    : 101
!   Vertical grid points  : 41
!   Azimuthal grid points : 360
!   Averaging period      : 24 hourly samples
!   Azimuthal wavenumber  : 1
!
! Notes:
!   All input and output data files are stored in big-endian,
!   unformatted, direct-access binary format.
!
!   The record lengths must be consistent with the record-length
!   convention of the Fortran compiler and the input data format.
!
!   Regularization is applied to the coefficients of the streamfunction
!   equation to mitigate numerical difficulties associated with the
!   loss of ellipticity.
!
!   The diagnosed tangential wind tendencies represent the indirect
!   contributions of the induced secondary circulations through radial
!   and vertical momentum advection, rather than the direct
!   contributions of the asymmetric forcing terms.
!
!   The current configuration performs four independent streamfunction
!   calculations at each of the 360 azimuthal grid points.
!
!   Users may investigate other azimuthal wavenumbers by modifying
!   the corresponding Fourier component indices in the 'read_file'
!   subroutine.
!
!   Although this program is configured for the WRF simulation of
!   Typhoon Francisco (2013), it can be adapted to other tropical
!   cyclone simulations by providing compatible input data and
!   adjusting the relevant computational parameters.
!
!   Due to the large size of the Fourier-decomposed input fields
!   and the repeated iterative solutions of the streamfunction
!   equation, this program may require substantial computational
!   time and memory.
!==============================================================================
module basicFields
    implicit none
    
    integer, parameter :: mkx = 41, wns = 5, namz = 101, t = 24
    real, parameter :: dr = 3000.0, dz = 500.0, top = 20000.0
    real, parameter :: Rd = 287.0, cp = 1004.5, g = 9.8062
    real, parameter :: fcori = 0.0000498815, p0 = 100000.0
    
    real :: r
    integer :: i, k, irec, lam, lamda

    real, dimension(:,:,:,:,:), allocatable :: wn_tk, wn_pres, wn_hdia, wn_mts
    real, dimension(:,:,:,:), allocatable :: ave_wn_tk, ave_wn_pres, ave_wn_hdia, ave_wn_mts ! Time average values

    real, dimension(1:360, 1:namz, 1:mkx) :: ave_wn1_tk, ave_wn1_pres, ave_wn1_hdia, ave_wn1_mts ! wn-1 Time average values

    real, dimension(1:namz, 1:mkx, 1:t) :: apo_tk, apo_pres, apo_w, apo_u, apo_v, apo_hdia, apo_rho

    real, dimension(1:namz, 1:mkx) :: ave_tk, ave_pres, ave_w, ave_u, ave_v, ave_hdia, ave_rho, & ! Azimuth average values
                                    vg, vag, tkg, tkag, rhog, presg, &
                                    grid_r, inverse_r, &
                                    dpdr
    real, dimension(1:namz) :: ave_ust
    real,dimension(1:namz,1:t):: apo_ust

    
    ! Declare subroutines
    contains

    function central_pdr(va)
        implicit none
        real,dimension(1:namz,1:mkx),INTENT(IN)::va
        real,dimension(1:namz,1:mkx)::central_pdr,pdr_va
        ! calculation of pdr

        do i=2,namz-1
        pdr_va(i,:)= (va(i+1,:)-va(i-1,:))/(2.0*dr)
        enddo

        i=1
        pdr_va(i,:)=(va(i+1,:)-va(i,:))/dr

        i=namz
        pdr_va(i,:)=(va(i,:)-va(i-1,:))/dr

        central_pdr=pdr_va
    end function central_pdr


    function central_pdz(va)
        implicit none
        real,dimension(1:namz,1:mkx)::central_pdz,pdz_va 
        real,dimension(1:namz,1:mkx),INTENT(IN)::va

      
        do k=2,mkx-1
        pdz_va(:,k)=(va(:,k+1)-va(:,k-1))/(2.0*dz)
        enddo
        k=1
        pdz_va(:,k)=(va(:,k+1)-va(:,k))/dz
        k=mkx
        pdz_va(:,k)=(va(:,k)-va(:,k-1))/dz
        central_pdz=pdz_va
    end function central_pdz

    function central_pdl(va)
        ! 4th-order central difference
        implicit none
        real, dimension(1:360,namz,1:mkx)::central_pdl, pdl_va
        real, dimension(1:360,namz,1:mkx),INTENT(IN)::va
        real, parameter :: pi_value =  3.141592654   ! π value

        do i = 3, 360 - 2
            pdl_va(i, :, :) = (-va(i+2,:,:)+8*va(i+1,:,:)-8*va(i-1,:,:)+va(i-2,:,:)) / (12 * pi_value / 180)
        enddo
        do i = 1,2
            pdl_va(i, :, :) = (va(i + 1, :, :) - va(i, :, :)) / (pi_value / 180)
        enddo
        do i = 359, 360
            pdl_va(i, :, :) = (va(i, :, :) - va(i - 1, :, :)) / (pi_value / 180)
        enddo

        central_pdl = pdl_va
    end function central_pdl


    subroutine read_file
        implicit none
        
        ! Read average field data
        open(16, file="19avephys.dat", &
             form='unformatted', access='direct', recl=namz*t*mkx, convert='big_endian')  
        
        irec = 0
        irec = irec + 1
        read(16, rec=irec) apo_tk
        irec = irec + 1
        read(16, rec=irec) apo_w
        irec = irec + 1
        read(16, rec=irec) apo_hdia
        irec = irec + 1
        read(16, rec=irec) apo_pres
        irec = irec + 1
        read(16, rec=irec) apo_u
        irec = irec + 1
        read(16, rec=irec) apo_v
        irec = irec + 1
        read(16, rec=irec) apo_rho
        close(16) 

        apo_pres = apo_pres * 1e2  ! hPa --> Pa
        apo_tk = apo_tk*(p0/apo_pres)**(Rd/cp)  ! temperature in K --> potential temperature 
        
        ! Extract time average from 1-24 hours (0 hour next day)
        
        ave_hdia = SUM(apo_hdia, DIM=3) / 24
        ave_pres = SUM(apo_pres, DIM=3) / 24
        ave_rho = SUM(apo_rho, DIM=3) / 24
        ave_tk = SUM(apo_tk, DIM=3) / 24
        ave_u = SUM(apo_u, DIM=3) / 24
        ave_v = SUM(apo_v, DIM=3) / 24
        ave_w = SUM(apo_w, DIM=3) / 24

        allocate(wn_tk(wns,1:360,1:namz,1:mkx,1:t))
        allocate(wn_pres(wns,1:360,1:namz,1:mkx,1:t))
        allocate(wn_hdia(wns,1:360,1:namz,1:mkx,1:t))
        allocate(wn_mts(wns,1:360,1:namz,1:mkx,1:t))
        
        ! Read Fourier output data
        open(17, file="fourier_output_5_thermalField.dat", &
             form='unformatted', access='direct', recl=5*namz*t*mkx*360, convert='big_endian')  
        
        irec = 0
        irec = irec + 1
        read(17, rec=irec) wn_tk
        irec = irec + 1
        read(17, rec=irec) wn_pres
        irec = irec + 1
        read(17, rec=irec) wn_hdia
        irec = irec + 1
        read(17, rec=irec) wn_mts
        close(17)

        wn_pres = wn_pres * 1e2  ! hPa --> Pa
        ! wn_tk = wn_tk*(p0/wn_pres)**(Rd/cp)
        ! In Fourier decomposition, T in K has been transformed into potential T.

        allocate(ave_wn_tk(wns,1:360,1:namz,1:mkx))
        allocate(ave_wn_pres(wns,1:360,1:namz,1:mkx))
        allocate(ave_wn_hdia(wns,1:360,1:namz,1:mkx))
        allocate(ave_wn_mts(wns,1:360,1:namz,1:mkx))

        ave_wn_tk = SUM(wn_tk, DIM=5) / 24
        ave_wn_pres = SUM(wn_pres, DIM=5) / 24
        ave_wn_hdia = SUM(wn_hdia, DIM=5) / 24
        ave_wn_mts = SUM(wn_mts, DIM=5) / 24

        deallocate(wn_tk,wn_pres,wn_hdia,wn_mts)

        ave_wn1_hdia = ave_wn_hdia(2,:,:,:) ! Fourier output wavenumber start from 0. We need wavenumber 1. 
        ave_wn1_pres = ave_wn_pres(2,:,:,:)
        ave_wn1_tk = ave_wn_tk(2,:,:,:)
        ave_wn1_mts = ave_wn_mts(2,:,:,:)

        deallocate(ave_wn_tk,ave_wn_pres,ave_wn_hdia,ave_wn_mts)

    end subroutine read_file

    
    subroutine gradienttheta (snx,snz,sdx,sdz,sv,btheta,stheta)
        implicit none
        integer,parameter::Num=200000
        integer snx,snz
        real sdx,sdz
        real,dimension(1:snx,1:snz)::C,fy,stheta,f,partial_C,sv,btheta
        real,dimension(1:snx,1:snz)::RR,phi,phi_new,dif
        real epison
        integer cont

        f(snx,:)=log(btheta(snx,:))  ! Rightmost boundary condition
        f(:,snz)=log(btheta(:,snz))
        ! f(:,:)=0.0

        do i=2,snx
            r=(i-1)*sdx
            C(i,:)=sv(i,:)*sv(i,:)/r+fcori*sv(i,:)
        enddo

        do k=1,snz
            if(k<snz)then
            partial_C(:,k)=(C(:,k+1)-C(:,k))/sdz
            else
            partial_C(:,k)=(C(:,k)-C(:,k-1))/sdz
            endif
        enddo
    
        phi(:,:)=0.0
        ! phi(:,:)=log(btheta(:,:))
        epison=0.000001
        do cont=1,Num
            do k=1,snz-1
            phi(snx,k)=f(snx,k)  
            phi(:,snz)=f(:,snz)  !
                do i=1,snx-1
                    RR(i,k)=sdz*g*phi(i+1,k)+C(i,k)*sdx*phi(i,k+1)-(sdx*C(i,k)+sdz*g)*phi(i,k)-sdx*sdz*partial_C(i,k)
                    phi_new(i,k)=phi(i,k)+RR(i,k)/(sdx*C(i,k)+sdz*g)
                    dif(i,k)=abs(phi_new(i,k)-phi(i,k))
                    phi(i,k)=phi_new(i,k)
                enddo
            enddo
        if(maxVal(dif(2:snx-1,1:snz-1))<epison)goto 111

        enddo
        !       print*,RR(2:snx-1,2:snz-1)
        111       print*,phi(2,20),cont,maxVal(dif(2:snx-1,1:snz-1))
  
        stheta=exp(phi)
    end subroutine gradienttheta

    subroutine gradientrho (snx,snz,sdx,sdz,sv,stheta,spres,srho)
        implicit none
        integer,parameter::Num=200000
        integer snx,snz
        real sdx,sdz
        real,dimension(1:snx,1:snz)::C,fy,stheta,f,partial_C,sv,spres,pi,srho
        real,dimension(1:snx,1:snz)::RR,phi,phi_new,dif
        real epison
        integer cont

        pi(snx,:)=(spres(snx,:)/(p0))**(Rd/cp)  ! Rightmost boundary condition
        srho(snx,:)=spres(snx,:)/(Rd*stheta(snx,:)*pi(snx,:))
        f(snx,:)=log(srho(snx,:))

        do i=2,snx
            r=(i-1)*sdx
            C(i,:)=sv(i,:)*sv(i,:)/r+fcori*sv(i,:)
        enddo
  
        do k=1,snz
            if(k<snz)then
            partial_C(:,k)=(C(:,k+1)-C(:,k))/sdz
            else
            partial_C(:,k)=(C(:,k)-C(:,k-1))/sdz
            endif
        enddo

        phi(:,:)=0.0
        epison=0.000001
        do cont=1,Num
        do k=1,snz-1
        phi(snx,k)=f(snx,k)
        phi(:,snz)=phi(:,snz-1)
        do i=1,snx-1
        RR(i,k)=sdz*g*phi(i+1,k)+C(i,k)*sdx*phi(i,k+1)-(sdx*C(i,k)+sdz*g)*phi(i,k)+sdx*sdz*partial_C(i,k)
        phi_new(i,k)=phi(i,k)+RR(i,k)/(sdx*C(i,k)+sdz*g)
        dif(i,k)=abs(phi_new(i,k)-phi(i,k))
        phi(i,k)=phi_new(i,k)
        enddo
        enddo
        if(maxVal(dif(2:snx-1,1:snz-1))<epison)goto 222

        enddo
        !       print*,RR(2:snx-1,2:snz-1)
        222       print*,phi(2,20),cont,maxVal(dif(2:snx-1,1:snz-1))
        do k=1,snz
        do i=1,snx
        srho(i,k)=exp(phi(i,k))
        enddo
        enddo

    end subroutine gradientrho

    
end module basicFields




module calc
use basicFields  ! Import parameters
use, intrinsic :: ieee_arithmetic, only: ieee_is_nan

implicit none
real, dimension(1:namz, 1:mkx) :: bA, bB1, bB2, bB, bC, bD, bM, bN
real, dimension(1:namz, 1:mkx) :: pdz_vg, pdr_vg, pdz_tkg, pdr_tkg, &
                                    beta, bomega, bxi, bzeta
real, dimension(1:namz, 1:mkx) :: bu, bw, hs, mmts
real, dimension(1:namz, 1:mkx) :: GG, &
                                  F1, F11, F12, &
                                  bphi, bphi_u, bphi_w

contains

function calc_phi (A,B,C,M,N,F0) result(phi)
    implicit none
    integer,parameter::Num=200000
    real :: phi(namz, mkx)
    real,dimension(1:namz,1:mkx)::A,B,C,M,N,F0
    real,dimension(1:namz,1:mkx)::RR,phi_new,dif
    real epison, omega
    integer cont

    phi(:,:)=0.0
    epison=0.000001
    omega=1.0
    do cont=1,Num
        phi(1,:)=0.0
        phi(namz,:)=phi(namz-1,:)
        phi(:,1)=0.0
        phi(:,mkx)=0.0
        do k=2,mkx-1
            do i=2,namz-1
                !partial differential eq: AΨrr+BΨrz+CΨzz+DΨr+EΨz=Forces
                !RR = (AΨrr+BΨrz+CΨzz+DΨr+EΨz-Forces)*dr**2*dz**2
                !Ψk+1 = Ψk + ωR/2 * (A/dr**2 + C/dz**2)**(-1)
                RR(i,k)=A(i,k)*dz*dz*(phi(i+1,k)+phi(i-1,k)-2.0*phi(i,k))  &
                        +C(i,k)*dr*dr*(phi(i,k+1)+phi(i,k-1)-2.0*phi(i,k))  &
                        ! B is the sum of two terms (B1, B2), negative sign included
                        +0.25*B(i,k)*dr*dz*(phi(i+1,k+1)+phi(i-1,k-1)-phi(i+1,k-1)-phi(i-1,k+1))  &
                        +0.5*M(i,k)*dr*dz*dz*(phi(i+1,k)-phi(i-1,k))  &
                        +0.5*N(i,k)*dz*dr*dr*(phi(i,k+1)-phi(i,k-1))  &
                        -dr*dr*dz*dz*F0(i,k)

                phi_new(i,k)=phi(i,k)+omega*RR(i,k)/(2.0*A(i,k)*dz*dz+2.0*C(i,k)*dr*dr)
                dif(i,k)=abs(phi_new(i,k)-phi(i,k))
                if (isnan(phi_new(i,k))) then
                    print*, 'NaN at i=', i, 'k=', k, 'RR=', RR(i,k), 'RR(i-1)=', RR(i-1,k), RR(i,k-1), RR(i-1,k-1), &
                     'denom=', 2.0*A(i,k)*dz*dz+2.0*C(i,k)*dr*dr
                    print*, 'A=', A(i,k), 'B=', B(i,k), 'C=', C(i,k)
                    stop
                endif
                phi(i,k)=phi_new(i,k)
        enddo
       enddo
       print*, cont, maxVal(dif(2:namz-1,2:mkx-1))
       if(maxVal(dif(2:namz-1,2:mkx-1))<epison)goto 333
       enddo
!       print*,RR(2:namz-1,2:mkx-1)
333       print*,phi(2,20),cont,maxVal(dif(2:namz-1,2:mkx-1))!, dif(2:namz-1,1:mkx-1)
end function calc_phi


subroutine SE_Holton
    implicit none

    pdz_vg  = central_pdz(vg)
    pdr_vg  = central_pdr(vg)
    pdz_tkg = central_pdz(tkg)
    pdr_tkg = central_pdr(tkg)
、
    bomega = vg * inverse_r
    bxi    = 2.0 * bomega + fcori
    bzeta  = bomega + pdr_vg
    beta   = bzeta + fcori

    open(24, file="uw_by_Holton_fullSE.dat", &
             form='unformatted', access='direct', recl=namz*mkx, convert='big_endian')  
    irec = 0
    irec = irec + 1
    read(24, rec=irec) bphi_u
    irec = irec + 1
    read(24, rec=irec) bphi_w
    close(24)

end subroutine SE_Holton


end module calc


program main
    use basicFields 
    use calc
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    
    implicit none
    integer i_orig
    real, dimension(1:namz, 1:mkx) :: pphi, pphi_u, pphi_w
    real, dimension(1:namz, 1:mkx) :: pA, pB1, pB2, pB, pC, pM, pN
    real, dimension(1:namz, 1:mkx) :: pdz_vag, pdr_vag, pdz_tkag, pdr_tkag, &
                                      peta, pomega, pxi, pzeta, &
                                      pdl_pprs,pdl_pth
    real, dimension(1:namz, 1:mkx) :: phs, pmmts, &
                                      F2, F21, F22, &
                                      F3, F31, F32, &
                                      F4, F41, F42
    real, dimension(1:namz, 1:mkx) :: term, &
                                      balanced_v_tend, balanced_th_tend, v_tendency
    real, dimension(360, namz, mkx, t) :: po_mmts
    real, dimension(1:360, 1:namz, 1:mkx) :: j_pdl_pprs, j_pdl_pth
    real, dimension(360) :: degs, rads
    character(3) :: c3
    character(2) :: c2
    character(1) :: c1

    call read_file

    do i = 1, namz
        r = (i-1) * dr
        grid_r(i,:) = r
        if (r > 0.0) then
            inverse_r(i,:) = 1.0 / r
        else
            inverse_r(i,:) = 0.0  
        endif
    enddo
 

    !########################################################
    open(18, file="gradientwinds.dat", &
             form='unformatted', access='direct', recl=namz*mkx, convert='big_endian')  
    irec = 0
    irec = irec + 1
    read(18, rec=irec) vg
    irec = irec + 1
    read(18, rec=irec) vag
    irec = irec + 1
    read(18, rec=irec) tkg
    irec = irec + 1
    read(18, rec=irec) rhog
    close(18) 
    !!############################################################################

! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!  PartI：balanced SE calculation  !!!!!!!!!!!!!!!!!!!!!!!!!!!!

    call SE_Holton
 
    bu = bphi_u
    bw = bphi_w

    !###########################################################################
    ! UASE calculation
    ! sym
    ! asym
    !###########################################################################

    pA=g*inverse_r/(rhog*tkg)*pdz_tkg
    pB1=-g*inverse_r/(rhog*tkg)*pdr_tkg
    pB2=-bxi*inverse_r/rhog*pdz_vg
    pC=bxi*beta*inverse_r/rhog
    pM=central_pdr(pA)+central_pdz(pB2)
    pN=central_pdz(pC)+central_pdr(pB1)
    pB=pB1+pB2


    !!########################### regularization #####################################
    do i=1,namz
        do k=1,mkx
            if (pA(i,k)<0.0) then
                pA(i,k)=pB(i,k)**2/(3.99*pC(i,k))
            endif
            if (pC(i,k)<0.0) then
                pC(i,k)=pB(i,k)**2/(3.99*pA(i,k))
            endif
        enddo
    enddo
    do i=1,namz
        do k=1,mkx
            if ((4*pA(i,k)*pC(i,k)-pB(i,k)**2)<0.0) then
                pB(i,k)=sign(1.0,pB(i,k))*sqrt(3.99*abs(pA(i,k)*pC(i,k)))
            endif
        enddo
    enddo
    !! ########################################################################################


!##################### main calculation of n>0 ##########################
    j_pdl_pprs =central_pdl(ave_wn1_pres)
    j_pdl_pth = central_pdl(ave_wn1_tk)

    do lamda = 1, 360
        !if (mod(lamda, 10) == 0) cycle   !
        lam = lamda 
 
        print *, "lambda =", lam

        if(lam<10)then
        write(c1,'(I1.1)') lam
        c3(1:2)='00'        
        c3(3:3)=c1        
        endif
        if((lam.ge.10).and.(lam<100))then
        write(c2,'(I2.2)') lam
        c3(1:1)='0'        
        c3(2:3)=c2        
        endif
        if(lam.ge.100)then
        write(c3,'(I3.3)') lam       
        endif 

        ! #################### asymmetric p & θ ##################################
        pdl_pprs=j_pdl_pprs(lam,:,:)
        pdl_pth=j_pdl_pth(lam,:,:)

        F31=central_pdz(bxi*inverse_r*pdl_pprs/rhog)
        F32=-central_pdr(g*bomega/tkg*pdl_pth)

        pphi=calc_phi(pA,pB,pC,pM,pN,F31)
        pphi_u = - central_pdz(pphi)*inverse_r/rhog
        pphi_w = central_pdr(pphi)*inverse_r/rhog

        v_tendency = -pphi_u*beta -pphi_w*pdz_vg 

        open(26, file="asym"//c3//"_in.dat", &
        form='unformatted', access='direct', recl=namz*mkx, convert='big_endian')
        write(26, rec=1) pphi_u
        write(26, rec=2) pphi_w
        write(26, rec=3) v_tendency

        pphi=calc_phi(pA,pB,pC,pM,pN,F32)
        pphi_u = - central_pdz(pphi)*inverse_r/rhog
        pphi_w = central_pdr(pphi)*inverse_r/rhog

        v_tendency = -pphi_u*beta -pphi_w*pdz_vg

        write(26, rec=4) pphi_u
        write(26, rec=5) pphi_w
        write(26, rec=6) v_tendency
        close(26) 
        ! ################ end of asymmetric p & θ ###############################

        ! -------------------------------------------------------------

        ! ############### asymmetric thermal and momentum sources ################
        phs = ave_wn1_hdia(lam,:,:) 
        pmmts = ave_wn1_mts(lam,:,:)

        F31=-central_pdz(bxi*pmmts)
        F32=central_pdr(g/tkg*phs)
        F3=F31+F32

        open(27, file="asym"//c3//"_ex.dat", &
        form='unformatted', access='direct', recl=namz*mkx, convert='big_endian')
        write(27, rec=1) phs
        write(27, rec=2) pmmts

        pphi=calc_phi(pA,pB,pC,pM,pN,F31)
        pphi_u = - central_pdz(pphi)*inverse_r/rhog
        pphi_w = central_pdr(pphi)*inverse_r/rhog

        v_tendency = -pphi_u*beta -pphi_w*pdz_vg

        write(27, rec=3) pphi_u
        write(27, rec=4) pphi_w
        write(27, rec=5) v_tendency

        pphi=calc_phi(pA,pB,pC,pM,pN,F32)
        pphi_u = - central_pdz(pphi)*inverse_r/rhog
        pphi_w = central_pdr(pphi)*inverse_r/rhog

        v_tendency = -pphi_u*beta -pphi_w*pdz_vg

        write(27, rec=6) pphi_u
        write(27, rec=7) pphi_w
        write(27, rec=8) v_tendency

        close(27)

    enddo
    ! ############## end of asymmetric thermal and momentum sources###########




end program main