!==============================================================================
! Diagnosis of Balanced and Unbalanced Secondary Circulations
! in WRF-Simulated Typhoon Francisco (2013) Using the UASE Framework
!
! Authors: Ruicong Qin and Zhanhong Ma
!
! Description:
!   This program diagnoses the balanced and unbalanced secondary
!   circulations of Typhoon Francisco (2013) using azimuthally and
!   temporally averaged fields derived from a simulation conducted
!   with the Weather Research and Forecasting (WRF) model.
!
!   The balanced secondary circulation is diagnosed using the pseudobalanced
!   and Holton formulations of the Sawyer-Eliassen equation.
!   The UASE framework is subsequently employed to diagnose the
!   secondary circulations associated with axisymmetric agradient
!   wind and unbalanced potential temperature perturbations.
!
! Main procedures:
!   1. Read and temporally average the azimuthally averaged WRF data.
!   2. Estimate the frictional momentum forcing from surface friction
!      velocity.
!   3. Construct the gradient wind-balanced reference state and
!      separate the balanced and unbalanced atmospheric fields.
!   4. Diagnose the balanced secondary circulation using the pseudobalanced
!      and Holton formulations of the Sawyer-Eliassen equation.
!   5. Diagnose the unbalanced secondary circulations associated with
!      agradient wind and unbalanced potential temperature perturbations
!      separately using the UASE framework.
!
! Output files:
!   gradientwinds.dat
!       Balanced and unbalanced atmospheric fields and frictional
!       momentum forcing.
!
!   00SE_Heng_coeffs.dat
!   00SE_Holton_coeffs.dat
!       Original coefficients of the Sawyer-Eliassen equation before
!       regularization, together with selected diagnostic fields.
!
!   00uw_by_Heng_fullSE.dat
!   00uw_by_Holton_fullSE.dat
!       Balanced radial and vertical velocities diagnosed using the
!       Heng and Holton formulations, respectively.
!
!   00uw_by_UASE_Vag.dat
!       Unbalanced secondary circulation and associated tangential
!       wind tendency induced by axisymmetric agradient wind
!       perturbations.
!
!   00uw_by_UASE_THag.dat
!       Unbalanced secondary circulation induced by axisymmetric
!       unbalanced potential temperature perturbations.
!
! Computational configuration:
!   Radial domain       : 0-300 km
!   Vertical domain     : 0-20 km
!   Radial grid spacing : 3 km
!   Vertical spacing    : 0.5 km
!   Radial grid points  : 101
!   Vertical grid points: 41
!   Averaging period    : 24 hourly samples
!
! Notes:
!   All input and output data files are stored in big-endian,
!   unformatted, direct-access binary format.
!
!   Regularization is applied to the coefficients of the streamfunction
!   equations to mitigate numerical difficulties associated with the
!   loss of ellipticity.
!
!   A fixed frictional layer depth of 511 m is used in the current
!   parameterization of frictional momentum forcing.
!
!   Although this program is configured for the WRF simulation of
!   Typhoon Francisco (2013), it can be adapted to other tropical
!   cyclone simulations by providing compatible input data and
!   adjusting the relevant computational parameters.
!
!   Users may customize the computational domain, averaging period,
!   frictional forcing parameterization, and regularization procedure
!   according to their simulation data and research objectives.
!==============================================================================
module basicFields
    implicit none
    
    integer, parameter :: mkx = 41, wns = 5, namz = 101, t = 24
    real, parameter :: dr = 3000.0, dz = 500.0, top = 20000.0
    real, parameter :: Rd = 287.0, cp = 1004.5, g = 9.8062
    real, parameter :: fcori = 0.0000498815, p0 = 100000.0
    
    real :: r
    integer :: i, k, irec, lam, lamda, aimhour  

    real, dimension(:,:,:,:,:), allocatable :: wn_tk, wn_pres, wn_hdia, wn_mts
    real, dimension(:,:,:,:), allocatable :: aim_wn_tk, aim_wn_pres, aim_wn_hdia, aim_wn_mts ! Time average values

    real, dimension(1:360, 1:namz, 1:mkx) :: aim_wn1_tk, aim_wn1_pres, aim_wn1_hdia, aim_wn1_mts ! wn-1 Time average values

    real, dimension(1:namz, 1:mkx, 1:t) :: apo_tk, apo_pres, apo_w, apo_u, apo_v, apo_hdia, apo_rho

    real, dimension(1:namz, 1:mkx) :: aim_tk, aim_pres, aim_w, aim_u, aim_v, aim_hdia, aim_rho, & ! Azimuth average values
                                    vg, vag, tkg, tkag, rhog, presg, &
                                    grid_r, inverse_r, &
                                    dpdr
    real, dimension(1:namz) :: aim_ust, aim_pblh
    real,dimension(1:namz,1:t):: apo_ust, apo_pblh
    real :: pblh
    character(3) :: c3
    character(2) :: c2
    character(1) :: c1

    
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
        ! f(:,1)=log(btheta(:,1))
        ! f(:,:) = log(btheta(:,:))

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
            phi(1,:)=phi(2,:)     
            ! phi(:,1)=f(:,1)      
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

        ! print*,stheta(1,:)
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
            phi(1,:)=phi(2,:)    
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
        
        
        srho=exp(phi)
     

    end subroutine gradientrho



    function bmmts_ust(u,v,rho,ustar,pblhh)
        implicit none
        real::z
        real,dimension(1:namz,1:mkx),INTENT(IN)::u,v,rho
        real,dimension(1:namz),INTENT(IN)::ustar
        real,dimension(1:namz)::tao, usfc
        real,dimension(1:namz,1:mkx)::bmmts_ust
        real,INTENT(IN) :: pblhh
        ! real :: bll 
        real, parameter :: bll=511
        real, parameter :: p = 0.5 ! 0.4 --> 0.6
        
        ! bll = real(pblhh)
        ! print*, bll

        usfc = sqrt(u(:,1)**2+v(:,1)**2)
        tao = - (rho(:,1)*ustar**2) * (v(:,1)/usfc)
        where (usfc < 0.5) tao = 0.0

        bmmts_ust=0.0

        do k = 1, 2
        z=(k-1)*dz
            ! bmmts_ust(:,k) = 2/bll*(1-z/bll)*tao
            bmmts_ust(:,k) = 2/bll * (1-z/bll)**p * tao
        end do
    end function bmmts_ust

    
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

    do k=1,mkx
        do i=1,namz
            if (ieee_is_nan(A(i,k)) .or. A(i,k) <= 0.0) A(i,k) = 1.0e-10
            if (ieee_is_nan(C(i,k)) .or. C(i,k) <= 0.0) C(i,k) = 1.0e-10
            if (ieee_is_nan(B(i,k))) B(i,k) = 0.0
            if (ieee_is_nan(M(i,k))) M(i,k) = 0.0
            if (ieee_is_nan(N(i,k))) N(i,k) = 0.0
            if (ieee_is_nan(F0(i,k))) F0(i,k) = 0.0
        enddo
    enddo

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
                if (ieee_is_nan(phi_new(i,k))) then
                    print*, 'NaN at i=', i, 'k=', k, 'RR=', RR(i,k), 'RR前=', RR(i-1,k), RR(i,k-1), RR(i-1,k-1), &
                     'denom=', 2.0*A(i,k)*dz*dz+2.0*C(i,k)*dr*dr
                    print*, 'A=', A(i,k), 'B=', B(i,k), 'C=', C(i,k)
                    stop
                endif
                phi(i,k)=phi_new(i,k)
        enddo
       enddo

       if (mod(cont,1000)==0) print*, cont, maxVal(dif(2:namz-1,2:mkx-1))
       
       if(maxVal(dif(2:namz-1,2:mkx-1))<epison)goto 333
       enddo
!       print*,RR(2:namz-1,2:mkx-1)
333       print*,phi(2,20),cont,maxVal(dif(2:namz-1,2:mkx-1))!, dif(2:namz-1,1:mkx-1)
end function calc_phi


subroutine SE_Heng
    implicit none

    GG = aim_v**2*inverse_r + fcori * aim_v

    pdz_vg = central_pdz(aim_v)
    pdz_tkg = central_pdz(aim_tk)
    pdr_vg = central_pdr(aim_v)
    pdr_tkg = central_pdr(aim_tk)

    bomega=aim_v*inverse_r
    bxi=2*bomega+fcori
    bzeta=bomega+pdr_vg
    beta=bzeta+fcori

    bA=g*inverse_r/(aim_rho*aim_tk)*central_pdz(log(aim_tk)) 
    bB=-2*g*inverse_r/(aim_rho*aim_tk)*central_pdr(log(aim_tk))
    bC=inverse_r/(aim_rho*aim_tk)*(bxi*beta-GG*central_pdr(log(aim_tk)))



    !########################### Save original ABC values before regularization #############################
    open(19, file=c2//"SE_Heng_coeffs.dat", &
             form='unformatted', access='direct', recl=namz*mkx*4, convert='big_endian')  
    irec = 0
    irec = irec + 1
    write(19, rec=irec) bA
    irec = irec + 1
    write(19, rec=irec) bB
    irec = irec + 1
    write(19, rec=irec) bC
    irec = irec + 1
    write(19, rec=irec) g*inverse_r/(aim_rho*aim_tk)
    irec = irec + 1
    write(19, rec=irec) central_pdz(log(aim_tk)) 
    irec = irec + 1
    write(19, rec=irec) mmts
    close(19)

    ! !########################### regularization #####################################
    do i=1,namz
        do k=1,mkx
            if (bA(i,k)<0.0) then
                bA(i,k)=bB(i,k)**2/(3.99*bC(i,k))
            endif
            if (bC(i,k)<0.0) then
                bC(i,k)=bB(i,k)**2/(3.99*bA(i,k))
            endif
        enddo
    enddo

    do i=1,namz
        do k=1,mkx
            if ((4*bA(i,k)*bC(i,k)-bB(i,k)**2)<0.0) then
                bB(i,k)=sign(1.0,bB(i,k))*sqrt(3.99*abs(bA(i,k)*bC(i,k)))
            endif
        enddo
    enddo
    !! ########################################################################################
    
    bM=central_pdr(bA)+central_pdz(bB/2)
    bN=central_pdz(bC)+central_pdr(bB/2)
    F1=central_pdr(g*hs/(aim_tk)**2)+central_pdz(GG*hs/(aim_tk)**2)-central_pdz(bxi*mmts/aim_tk)
    F11=central_pdr(g*hs/(aim_tk)**2)+central_pdz(GG*hs/(aim_tk)**2)
    F12=-central_pdz(bxi*mmts/aim_tk)

    bphi = calc_phi(bA,bB,bC,bM,bN,F1)
    bphi_u = - central_pdz(bphi)*inverse_r/aim_rho
    bphi_w = central_pdr(bphi)*inverse_r/aim_rho

    open(20, file=c2//"uw_by_Heng_fullSE.dat", &
             form='unformatted', access='direct', recl=namz*mkx*4, convert='big_endian')  
    irec = 0
    irec = irec + 1
    write(20, rec=irec) bphi_u
    irec = irec + 1
    write(20, rec=irec) bphi_w
    close(20)

end subroutine SE_Heng


subroutine SE_Holton
    implicit none

    GG = vg**2*inverse_r + fcori * vg

    pdz_vg = central_pdz(vg)
    pdz_tkg = central_pdz(tkg)
    pdr_vg = central_pdr(vg)
    pdr_tkg = central_pdr(tkg)

    bomega=vg*inverse_r
    bxi=2*bomega+fcori
    bzeta=bomega+pdr_vg
    beta=bzeta+fcori

    bA=g*inverse_r/(rhog*tkg)*central_pdz(log(tkg)) 
    bB=-2*g*inverse_r/(rhog*tkg)*central_pdr(log(tkg))
    bC=inverse_r/(rhog*tkg)*(bxi*beta-GG*central_pdr(log(tkg)))

    !########################### Save original ABC values before regularization #############################
    open(19, file=c2//"SE_Holton_coeffs.dat", &
             form='unformatted', access='direct', recl=namz*mkx*4, convert='big_endian')  
    irec = 0
    irec = irec + 1
    write(19, rec=irec) bA
    irec = irec + 1
    write(19, rec=irec) bB
    irec = irec + 1
    write(19, rec=irec) bC
    irec = irec + 1
    write(19, rec=irec) g*inverse_r/(rhog*tkg)
    irec = irec + 1
    write(19, rec=irec) central_pdz(log(tkg)) 
    irec = irec + 1
    write(19, rec=irec) mmts
    close(19)
    
    ! !########################### regularization #####################################
    do i=1,namz
        do k=1,mkx
            if (bA(i,k)<0.0) then
                bA(i,k)=bB(i,k)**2/(3.99*bC(i,k))
            endif
            if (bC(i,k)<0.0) then
                bC(i,k)=bB(i,k)**2/(3.99*bA(i,k))
            endif
        enddo
    enddo

    do i=1,namz
        do k=1,mkx
            if ((4*bA(i,k)*bC(i,k)-bB(i,k)**2)<0.0) then
                bB(i,k)=sign(1.0,bB(i,k))*sqrt(3.99*abs(bA(i,k)*bC(i,k)))
            endif
        enddo
    enddo
    !! ########################################################################################

    bM=central_pdr(bA)+central_pdz(bB/2)
    bN=central_pdz(bC)+central_pdr(bB/2)
    F1=central_pdr(g*hs/(tkg)**2)+central_pdz(GG*hs/(tkg)**2)-central_pdz(bxi*mmts/tkg)
    F11=central_pdr(g*hs/(tkg)**2)+central_pdz(GG*hs/(tkg)**2)
    F12=-central_pdz(bxi*mmts/tkg)

    bphi = calc_phi(bA,bB,bC,bM,bN,F1)
    bphi_u = - central_pdz(bphi)*inverse_r/rhog
    bphi_w = central_pdr(bphi)*inverse_r/rhog 

    open(24, file=c2//"uw_by_Holton_fullSE.dat", &
             form='unformatted', access='direct', recl=namz*mkx*4, convert='big_endian')  
    irec = 0
    irec = irec + 1
    write(24, rec=irec) bphi_u
    irec = irec + 1
    write(24, rec=irec) bphi_w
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

    real,dimension(1:5,1:360,1:namz,1:mkx,1:t)::wn_w, wn_radi, wn_tang
    real,dimension(1:360,1:namz,1:mkx)::wn1_w, wn1_radi, wn1_tang
    real, dimension(360, namz, mkx, t) :: po_mmts
    real, dimension(1:360, 1:namz, 1:mkx) :: j_pdl_pprs, j_pdl_pth
    real, dimension(360) :: degs, rads


    do i = 1, namz
        r = (i-1) * dr
        grid_r(i,:) = r
        if (r > 0.0) then
            inverse_r(i,:) = 1.0 / r
        else
            inverse_r(i,:) = 0.0  
        endif
    enddo
    
    ! iterate 1-24 hours (0 hour next day)


        write(c2,'(I2.2)') 00

        ! Read azimuthally averaged data (namz, mkx, t)
        open(16, file="19avephys.dat", &
             form='unformatted', access='direct', recl=namz*t*mkx*4, convert='big_endian')  
        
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
        
        aim_hdia = sum(apo_hdia, dim=3)/24
        aim_pres = sum(apo_pres, dim=3)/24  
        aim_rho = sum(apo_rho, dim=3)/24
        aim_tk = sum(apo_tk, dim=3)/24
        aim_u = sum(apo_u, dim=3)/24
        aim_v = sum(apo_v, dim=3)/24
        aim_w = sum(apo_w, dim=3)/24

        open(21, file="19PBLavephys.dat", &
             form='unformatted', access='direct', recl=namz*t*4, convert='big_endian')  
        irec = 0
        irec = irec + 1 ! apo_cd
        irec = irec + 1 ! apo_cda
        irec = irec + 1
        read(21, rec=irec) apo_ust
        irec = irec + 1 !apo_pblh
        read(21, rec=irec) apo_pblh
        close(21) 

   
        aim_ust = sum(apo_ust, dim=2)/24
        aim_pblh = sum(apo_pblh, dim=2)/24
        pblh = sum(aim_pblh)/real(namz)
    
    
    hs=aim_hdia
    mmts=bmmts_ust(aim_u,aim_v,aim_rho,aim_ust,pblh)


    !!###Holton balance
    vg = -fcori*grid_r*0.5+sqrt((fcori*grid_r*0.5)**2.0+central_pdr(aim_pres)*(grid_r/aim_rho))
    do i=1,namz
    do k=1,mkx
        if (ieee_is_nan(vg(i,k))) then
            vg(i,k) = 0.0  
        end if
    enddo
    enddo

    !!###agradient wind
    vag = aim_v - vg

    call gradienttheta (namz,mkx,dr,dz,vg,aim_tk,tkg)
    call gradientrho (namz,mkx,dr,dz,vg,tkg,aim_pres,rhog)

    ! open(18, file="C:/mine_eatgrass/research_projects/datas/COUP_Francisco/date19/gradientwinds.dat", &
    !          form='unformatted', access='direct', recl=namz*mkx*4, convert='big_endian')  
    ! irec = 0
    ! irec = irec + 1
    ! read(18, rec=irec) vg
    ! irec = irec + 1
    ! read(18, rec=irec) vag
    ! irec = irec + 1
    ! read(18, rec=irec) tkg
    ! irec = irec + 1
    ! read(18, rec=irec) rhog
    ! close(18) 
    !!############################################################################

    tkag = aim_tk - tkg


    !########################################################
    open(18, file="gradientwinds.dat", &
             form='unformatted', access='direct', recl=namz*mkx*4, convert='big_endian')  
    irec = 0
    irec = irec + 1
    write(18, rec=irec) vg
    irec = irec + 1
    write(18, rec=irec) vag
    irec = irec + 1
    write(18, rec=irec) tkg
    irec = irec + 1
    write(18, rec=irec) rhog
    irec = irec + 1
    write(18, rec=irec) mmts
    irec = irec + 1
    write(18, rec=irec) tkag
    close(18) 


! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!  PartI：balanced SE calculation  !!!!!!!!!!!!!!!!!!!!!!!!!!!!

    call SE_Heng
    call SE_Holton
 
    bu = bphi_u
    bw = bphi_w

    !###########################################################################
    ! UASE calculation (...)
    ! sym (...)
    ! asym
    !###########################################################################


    pA=g*inverse_r/(rhog*tkg)*pdz_tkg
    pB1=-g*inverse_r/(rhog*tkg)*pdr_tkg
    pB2=-bxi*inverse_r/rhog*pdz_vg
    pB=pB1+pB2
    pC=bxi*beta*inverse_r/rhog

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

    pM=central_pdr(pA)+central_pdz(pB2)
    pN=central_pdz(pC)+central_pdr(pB1)
    

    pdr_vag = central_pdr(vag)
    pomega=vag*inverse_r
    pzeta=pomega+pdr_vag
    pxi=2*pomega+fcori
    peta=pzeta+fcori
    pdr_tkag=central_pdr(tkag)
    pdz_vag=central_pdz(vag)
    pdz_tkag=central_pdz(tkag)

! !!##################### main calculation of n=0 ##########################
    F21=central_pdz(bxi*(bu*pzeta+bw*pdz_vag))
    F22=-central_pdr(g/tkg*(bu*pdr_tkag+bw*pdz_tkag))

    F21(:, 31:) = 0.0 
    F22(:, 31:) = 0.0 

    F2 = F21+F22

    pphi=calc_phi(pA,pB,pC,pM,pN,F21)
    pphi_u = - central_pdz(pphi)*inverse_r/rhog
    pphi_w = central_pdr(pphi)*inverse_r/rhog

    v_tendency = -bu*pzeta -bw*pdz_vag -pphi_u*beta -pphi_w*pdz_vg

    open(23, file=c2//"uw_by_UASE_Vag.dat", &
    form='unformatted', access='direct', recl=namz*mkx*4, convert='big_endian')
    write(23, rec=1) pphi_u
    write(23, rec=2) pphi_w
    write(23, rec=3) v_tendency
    close(23)

    pphi=calc_phi(pA,pB,pC,pM,pN,F22)
    pphi_u = - central_pdz(pphi)*inverse_r/rhog
    pphi_w = central_pdr(pphi)*inverse_r/rhog

    open(23, file=c2//"uw_by_UASE_THag.dat", &
    form='unformatted', access='direct', recl=namz*mkx*4, convert='big_endian')
    write(23, rec=1) pphi_u
    write(23, rec=2) pphi_w
    write(23, rec=3) v_tendency
    close(23)


! !!#####################################################################



end program main