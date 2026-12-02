! =====================================================================
!  NE2P_3DW_TRUE : (e,2e) on Ne 2p in the full three-body distorted
!  wave (3DW) approximation : the exact Coulomb factor C(r12) between
!  the scattered and ejected electrons is INSIDE the T-matrix integral.
!
!  T3DW = T_DWBA + int int X(r1) [C*(r12)-1] (1/r12 - u2(r1)) Y(r2)
!    X = chi_s^-* chi_i^+ , Y = chi_e^-* phi_2p , r12 = r1 - r2
!    C(r) = exp(-pi g/2) Gamma(1-i g) 1F1(i g,1,-i(k12 r + k12.r)) ,
!    k12 = (ks-ke)/2 , g = 1/|ks-ke|   (Madison, Chaluvada thesis Eq. 8)
!  [C*-1] = (C0-1) + [C*(r12)-C0] , C0 = C*(0) :
!    (C0-1) part : exact multipole kernel W(r1) of 1/r12 - u2
!    [C*-C0]/r12 : bounded -> direct quadrature over r2 (6D)
!  The correction is computed for r1 < rbox (C = 1 outside, i.e. pure
!  DWBA there ; convergence in rbox to be checked). Projectile : plane-
!  wave part on the 3D r1 grid, distorted-minus-plane part by partial
!  waves (li, ls <= lpd).
!  Below: the DWBA part, partial-wave method, atomic units.
!
!  T = < chi_s^-(r1) chi_e^-(r2) | 1/r12 - u2(r1) | phi_2p(r2) chi_i^+(r1) >
!      x PCI factor (Gamow or Ward-Macek, applied to |T|^2)
!
!  - incident and scattered electrons : distorted waves in the static
!    potential of neutral Ne (short range)  [iproj=1]
!    or plane waves                                 [iproj=0]
!  - ejected electron : distorted wave in the static potential of Ne+
!    (asymptotic charge 1)
!  - u2 = static potential of the active 2p electron (frozen core,
!    V - U_i = 1/r12 - u2(r1))
!  - partial waves (Madison & Al-Hagan ; Chaluvada thesis Eqs. 22, 37-48):
!      chi^+(k,r)  = 4pi/(kr) sum i^l     e^{+i th_l} u_l Y_lm(r) Y*_lm(k)
!      chi^-*(k,r) = 4pi/(kr) sum (-i)^l  e^{+i th_l} u_l Y*_lm(r) Y_lm(k)
!      th_l = sigma_l + delta_l , u_l -> sin(kr - l pi/2 - eta ln 2kr + th_l)
!  - projectile partial waves l <= lproj are summed numerically ; the
!    rest is added exactly through the plane-wave (Born) term in closed
!    form ("Born subtraction"):
!      T = T_B + sum_{li,ls<=lproj} [ T_DW(li,ls) - T_PW(li,ls) ]
!      T_B = (4pi/K^2) [ M(K) - rho2(K) M(0) ] ,
!      M(Q) = < chi_e^- | exp(iQ.r) | phi_2p >
!  - TDCS = sum_{m0} 2 (ks ke/ki) |T|^2 / (2pi)^5 * PCI  (no exchange)
!
!  Ne Hartree-Fock orbitals : Clementi-Roetti STO (as in Ne2p-37-DW.for)
!  Input : namelist file ne3dw.inp (see README.md)
! =====================================================================
program ne2p_3dw
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), parameter :: pi = 3.141592653589793d0, hartree = 27.211386d0
  complex(dp), parameter :: ci = (0.d0,1.d0)
  ! ---- input
  real(dp) :: ei=150.d0, ee=10.d0, eio=21.6d0, es_fix=0.d0, ths=5.d0, phs=180.d0
  real(dp) :: rmax=60.d0, h=0.005d0, ath0=0.d0, ath1=360.d0
  integer  :: lproj=40, lej=12, ipci=1, iproj=1, icheck=0, nang=73
  character(len=80) :: outfile='ne2p_3dw.dat'
  integer :: i3dw=1, lg=24, lpd=30, n2t=20, n2p=40, ng2=6
  real(dp) :: rbox=20.d0, dr1=0.25d0, ftap=0.5d0
  namelist /inp/ ei, ee, eio, es_fix, ths, phs, rmax, h, lproj, lej, ipci, iproj, &
       icheck, nang, ath0, ath1, outfile, i3dw, lg, lpd, n2t, n2p, ng2, rbox, dr1, ftap
  ! ---- grid, orbitals, potentials
  integer :: n, i, l, li, ls, le, lam, mu, m0, me, ia, iret, lmx
  real(dp), allocatable :: r(:), r2p(:), s1s(:), s2s(:), s2p(:), vneu(:), vion(:), u2(:), v0(:)
  real(dp), allocatable :: ui(:,:), us(:,:), ue(:,:), ui0(:,:), us0(:,:), fe(:), w(:,:,:)
  real(dp), allocatable :: thi(:), ths_(:), the(:), thi0(:), ths0(:)
  complex(dp), allocatable :: dd(:,:,:,:)
  real(dp) :: es, ki, ks, ke, kx, ky, kz, kvec(3), ksv(3), kev(3), kk, thk, phk
  real(dp) :: the_e, x, rdw, rpw, sf, rho2k, fac0, pcif, tdcs, tdcs_b, a1, a2, g
  complex(dp) :: t(-1:1), tb(-1:1), mq(-1:1), m0q(-1:1), tsum, ylme, ylms, tpw(-1:1)
  real(dp), allocatable :: jl(:), jrad(:,:,:)
  real(dp) :: snorm
  ! ---- true 3DW arrays
  integer :: n2, nr2, n1, nr1, n1t, n1p, nlm, nlw, nbox
  real(dp), allocatable :: x2(:), y2(:), z2(:), w2(:), rn2(:), ue2(:,:), rp2(:)
  integer, allocatable :: ir2(:), lml(:), lmm(:), ir1(:), ia1(:)
  real(dp), allocatable :: x1(:), y1(:), z1(:), w1(:), r1n(:), wa1(:), u2n(:)
  complex(dp), allocatable :: ylt(:,:), wlm(:,:,:), prod(:,:,:)
  complex(dp) :: pbox(-1:1), dbox(-1:1), t3(-1:1), tpw3(-1:1), cg0
  real(dp) :: tdcs3, tdcsp3, tdcsdw, tdcsg
  real(dp), external :: gaunt, simpson
  complex(dp), external :: ylm

  open(10, file='ne3dw.inp', status='old')
  read(10, nml=inp)
  close(10)

  if (es_fix > 0.d0) ei = es_fix + ee + eio
  es = ei - ee - eio
  ki = sqrt(2.d0*ei/hartree) ; ks = sqrt(2.d0*es/hartree) ; ke = sqrt(2.d0*ee/hartree)
  n = nint(rmax/h)
  if (mod(n,2) == 1) n = n + 1
  allocate(r(0:n), r2p(0:n), s1s(0:n), s2s(0:n), s2p(0:n), vneu(0:n), vion(0:n), u2(0:n), v0(0:n))
  do i = 0, n
     r(i) = i*h
  end do

  ! ---- orbitals and screening functions S(r) = r * v_orb(r)
  call orbitals(n, r, r2p, s1s, s2s, s2p)
  do i = 1, n
     vion(i) = -(10.d0 - 2.d0*s1s(i) - 2.d0*s2s(i) - 5.d0*s2p(i))/r(i)
     vneu(i) = -(10.d0 - 2.d0*s1s(i) - 2.d0*s2s(i) - 6.d0*s2p(i))/r(i)
     u2(i)   = s2p(i)/r(i)
  end do
  vion(0) = 0.d0 ; vneu(0) = 0.d0 ; u2(0) = 0.d0 ; v0 = 0.d0
  write(*,'(a,3f10.6)') ' screening at rmax (1s,2s,2p) :', s1s(n), s2s(n), s2p(n)
  write(*,'(a,2f10.6)') ' Z_ion(rmax), Z_neu(rmax)    :', -vion(n)*r(n), -vneu(n)*r(n)
  write(*,'(a,3f9.4)') ' ki, ks, ke (a.u.) :', ki, ks, ke

  ! ---- continuum radial functions
  allocate(ui(0:n,0:lproj), us(0:n,0:lproj), ui0(0:n,0:lproj), us0(0:n,0:lproj), ue(0:n,0:lej))
  allocate(thi(0:lproj), ths_(0:lproj), thi0(0:lproj), ths0(0:lproj), the(0:lej))
  do l = 0, lproj
     if (iproj == 1) then
        call dwave(n, h, r, vneu, 0.d0, ki, l, ui(:,l), thi(l))
        call dwave(n, h, r, vneu, 0.d0, ks, l, us(:,l), ths_(l))
     end if
     call dwave(n, h, r, v0, 0.d0, ki, l, ui0(:,l), thi0(l))
     call dwave(n, h, r, v0, 0.d0, ks, l, us0(:,l), ths0(l))
  end do
  if (icheck == 2) then                ! Coulomb limit of the ejected waves
     vion(1:n) = -1.d0/r(1:n)
     call coulomb_check(n, h, r, vion, ke, min(lej,8))
     stop
  end if
  do l = 0, lej
     call dwave(n, h, r, vion, 1.d0, ke, l, ue(:,l), the(l))
  end do
  write(*,'(a,6f9.4)') ' ejected phases th_l (l=0..5)     :', the(0:min(5,lej))
  if (iproj == 1) write(*,'(a,6f9.4)') ' incident delta_l (l=0..5)        :', thi(0:5)
  write(*,'(a,2es10.2)') ' plane-wave check |delta_0|,|delta_lproj| :', abs(thi0(0)), abs(thi0(lproj))

  ! ---- W(r1 ; le, lam) = int fe(r2) gamma_lam(r1,r2) dr2 , fe = u_e R_2p r2 / ke
  !      lam = 0 : minus u2(r1) * int fe
  allocate(fe(0:n), w(0:n,0:lej,0:lej+1))
  w = 0.d0
  do le = 0, lej
     fe = ue(:,le)*r2p*r/ke
     do lam = abs(le-1), le+1
        call wkernel(n, h, r, fe, lam, w(:,le,lam))
        if (lam == 0) w(:,le,0) = w(:,le,0) - u2*simpson(n, h, fe)
     end do
  end do

  ! ---- radial integrals : dd = e^{i(thi+ths)} R_DW - R_PW  (or R_PW alone for icheck)
  allocate(dd(0:lproj,0:lproj,0:lej,0:lej+1))
  dd = (0.d0,0.d0)
  do le = 0, lej
  do lam = abs(le-1), le+1
  do li = 0, lproj
  do ls = abs(li-lam), min(li+lam, lproj)
     if (mod(li+ls+lam,2) /= 0) cycle
     rpw = simpson(n, h, us0(:,ls)*ui0(:,li)*w(:,le,lam))/(ki*ks)
     if (iproj == 1) then
        rdw = simpson(n, h, us(:,ls)*ui(:,li)*w(:,le,lam))/(ki*ks)
        dd(li,ls,le,lam) = exp(ci*(thi(li)+ths_(ls)))*rdw - rpw
     else
        dd(li,ls,le,lam) = rpw          ! used only by icheck
     end if
  end do
  end do
  end do
  end do

  ! ---- radial integrals of the Born term : J(le,lam,Q) = int u_e R j_lam(Q r) r dr / ke
  allocate(jl(0:lej+1), jrad(0:lej,0:lej+1,2))

  ! ---- kinematics
  kvec = (/ 0.d0, 0.d0, ki /)
  ksv = ks*(/ sin(ths*pi/180.d0)*cos(phs*pi/180.d0), sin(ths*pi/180.d0)*sin(phs*pi/180.d0), &
       cos(ths*pi/180.d0) /)
  kx = kvec(1)-ksv(1) ; ky = kvec(2)-ksv(2) ; kz = kvec(3)-ksv(3)
  kk = sqrt(kx*kx+ky*ky+kz*kz)
  call angles(kx, ky, kz, thk, phk)
  write(*,'(a,f8.4,a,f8.2,a)') ' momentum transfer K =', kk, ' a.u. , direction ', &
       thk*180.d0/pi, ' deg'
  do le = 0, lej
     do lam = 0, lej+1
        jrad(le,lam,1) = 0.d0
        jrad(le,lam,2) = 0.d0
     end do
  end do
  do le = 0, lej
     fe = ue(:,le)*r2p*r/ke
     do i = 1, n
        call sphj(lej+1, kk*r(i), jl)
        do lam = 0, lej+1
           w(i,le,min(lam,lej+1)) = fe(i)*jl(lam)  ! reuse w as scratch
        end do
     end do
     w(0,le,:) = 0.d0
     do lam = 0, lej+1
        jrad(le,lam,1) = simpson(n, h, w(:,le,lam))
     end do
     jrad(le,0,2) = simpson(n, h, fe)              ! Q = 0 : only lam = 0
  end do
  ! form factor of the active 2p density
  do i = 0, n
     call sphj(0, kk*r(i), jl)
     fe(i) = r2p(i)**2*r(i)**2*jl(0)
  end do
  rho2k = simpson(n, h, fe)
  do i = 0, n
     fe(i) = r2p(i)**2*r(i)**2
  end do
  snorm = simpson(n, h, fe)
  write(*,'(a,f10.6)') ' norm of 2p :', snorm

  ! ---- PCI
  open(11, file=trim(outfile), status='replace')
  if (i3dw == 1) then
     call setup3dw()
     write(11,'(a)') '# theta_e  TDCS_3DW(exact PCI)  TDCS_DWBA(no PCI)  TDCS_DWBA*Gamow  TDCS_PWproj+DWej+exactPCI  |C0|^2'
  else
     write(11,'(a)') '# theta_e(deg)  TDCS(DWBA or DW+PCI)  TDCS(Born: PW projectile, DW ejected, same PCI)  PCI factor'
  end if
  if (icheck == 1) write(*,'(a)') ' CHECK: theta_e , |T_B| , |sum_l T_PW| , ratio (m0=0)'
  fac0 = 2.d0*ks*ke/ki/(2.d0*pi)**5
  do ia = 1, nang
     the_e = ath0 + (ath1-ath0)*(ia-1)/max(1,nang-1)
     kev = ke*(/ sin(the_e*pi/180.d0), 0.d0, cos(the_e*pi/180.d0) /)
     ! Born term (plane-wave projectile, distorted ejected wave)
     do m0 = -1, 1
        mq(m0) = mmat(m0, kx, ky, kz, 1)
        m0q(m0) = mmat(m0, 0.d0, 0.d0, 1.d0, 2)
        tb(m0) = 4.d0*pi/kk**2*(mq(m0) - rho2k*m0q(m0))
     end do
     ! distorted-wave correction
     do m0 = -1, 1
        tsum = (0.d0,0.d0)
        do le = 0, lej
        do lam = abs(le-1), le+1
        do mu = -lam, lam
           me = m0 - mu
           if (abs(me) > le) cycle
           a2 = (-1)**abs(me+mu) * gaunt(le,-me, lam,-mu, 1,m0)
           if (a2 == 0.d0) cycle
           ylme = ylm(le, me, kev(1), kev(2), kev(3))
           do li = 0, lproj
           do ls = max(abs(li-lam),abs(mu)), min(li+lam, lproj)
              if (mod(li+ls+lam,2) /= 0) cycle
              a1 = (-1)**abs(mu) * gaunt(ls,-mu, lam,mu, li,0)
              if (a1 == 0.d0) cycle
              ylms = ylm(ls, mu, ksv(1), ksv(2), ksv(3))
              tsum = tsum + (4.d0*pi)**4/(2*lam+1) * ci**li * (-ci)**ls * (-ci)**le &
                   * exp(ci*the(le)) * sqrt((2*li+1)/(4.d0*pi)) * ylms * ylme * a1 * a2 &
                   * dd(li,ls,le,lam)
           end do
           end do
        end do
        end do
        end do
        if (icheck == 1) then
           tpw(m0) = tsum
        else if (iproj == 1) then
           t(m0) = tb(m0) + tsum
        else
           t(m0) = tb(m0)
        end if
     end do
     if (icheck == 1) then
        write(*,'(f8.2,2es14.5,2f10.5)') the_e, abs(tb(0)), abs(tpw(0)), tpw(0)/tb(0)
        cycle
     end if
     if (i3dw == 1) then
        call box3dw(pbox, dbox, cg0)
        tdcs3 = 0.d0 ; tdcsp3 = 0.d0 ; tdcsdw = 0.d0
        do m0 = -1, 1
           if (icheck == 3) then
              write(*,'(a,i3,a,2es14.5,a,2es14.5)') ' m0=',m0,'  T_DWBA=',t(m0),'  Pbox+Dbox=',pbox(m0)+dbox(m0)
              cycle
           end if
           t3(m0) = t(m0) + pbox(m0) + dbox(m0)
           tpw3(m0) = tb(m0) + pbox(m0)
           tdcs3  = tdcs3  + fac0*abs(t3(m0))**2
           tdcsp3 = tdcsp3 + fac0*abs(tpw3(m0))**2
           tdcsdw = tdcsdw + fac0*abs(t(m0))**2
        end do
        if (icheck == 3) cycle
        tdcsg = tdcsdw*pci(1, ksv, kev)
        write(11,'(f9.2,4es16.7,f10.5)') the_e, tdcs3, tdcsdw, tdcsg, tdcsp3, abs(cg0)**2
        write(*,'(a,f8.2,a,4es13.5)') ' theta_e',the_e,' : 3DW, DWBA, DWBA*Gamow, PWproj-3DW =', &
             tdcs3, tdcsdw, tdcsg, tdcsp3
        call flush(6)
        cycle
     end if
     pcif = pci(ipci, ksv, kev)
     tdcs = 0.d0 ; tdcs_b = 0.d0
     do m0 = -1, 1
        tdcs   = tdcs   + fac0*abs(t(m0))**2*pcif
        tdcs_b = tdcs_b + fac0*abs(tb(m0))**2*pcif
     end do
     write(11,'(f9.2,2es16.7,f10.5)') the_e, tdcs, tdcs_b, pcif
  end do
  close(11)
  write(*,'(a,a)') ' output : ', trim(outfile)

contains

  ! ===============================================================
  ! SETUP3DW : r2 grid (orbital region), r1 grid (box r1 < rbox),
  ! Y_LM table on the r1 angular grid, projectile products for D_box
  ! ===============================================================
  subroutine setup3dw()
    integer :: ib, ig, jt, jp, j, l, ilm, ip, li, ls, ll, mm, ia
    real(dp) :: xg(100), wg(100), xt(200), wt(200), br(7), ct, st, ph, rr
    real(dp), allocatable :: wr2(:)
    if (lg < lej+1) stop 'lg must be >= lej+1'
    if (lpd > lproj) stop 'lpd must be <= lproj'
    nbox = nint(rbox/h)
    if (mod(nbox,2) == 1) nbox = nbox + 1
    if (nbox > n) stop 'rbox > rmax'
    ! ---- r2 grid : Gauss panels on [0,10] x Gauss cos(theta) x uniform phi
    br = (/ 0.d0, 0.5d0, 1.5d0, 3.d0, 5.d0, 7.5d0, 10.d0 /)
    call gauleg(ng2, xg, wg)
    nr2 = 6*ng2
    allocate(rn2(nr2), wr2(nr2), ue2(nr2,0:lej), rp2(nr2))
    ip = 0
    do ib = 1, 6
       do ig = 1, ng2
          ip = ip + 1
          rn2(ip) = 0.5d0*(xg(ig)*(br(ib+1)-br(ib)) + br(ib+1) + br(ib))
          wr2(ip) = 0.5d0*wg(ig)*(br(ib+1)-br(ib))
       end do
    end do
    do ip = 1, nr2
       rp2(ip) = interp(r2p, rn2(ip))
       do l = 0, lej
          ue2(ip,l) = interp(ue(:,l), rn2(ip))
       end do
    end do
    call gauleg(n2t, xt, wt)
    n2 = nr2*n2t*n2p
    allocate(x2(n2), y2(n2), z2(n2), w2(n2), ir2(n2))
    ip = 0
    do ig = 1, nr2
    do jt = 1, n2t
    do jp = 1, n2p
       ip = ip + 1
       ct = xt(jt) ; st = sqrt(1.d0-ct*ct) ; ph = 2.d0*pi*(jp-0.5d0)/n2p
       x2(ip) = rn2(ig)*st*cos(ph) ; y2(ip) = rn2(ig)*st*sin(ph) ; z2(ip) = rn2(ig)*ct
       w2(ip) = wr2(ig)*rn2(ig)**2*wt(jt)*2.d0*pi/n2p
       ir2(ip) = ig
    end do
    end do
    end do
    ! ---- r1 grid : midpoints in r (step dr1) x Gauss cos(theta) x uniform phi
    nr1 = nint(rbox/dr1) ; n1t = lg + 2 ; n1p = 2*lg + 2
    call gauleg(n1t, xt, wt)
    n1 = nr1*n1t*n1p
    allocate(r1n(nr1), u2n(nr1), x1(n1), y1(n1), z1(n1), w1(n1), ir1(n1), ia1(n1), wa1(n1t*n1p))
    do j = 1, nr1
       r1n(j) = (j-0.5d0)*dr1
       u2n(j) = interp(u2, r1n(j))
    end do
    nlm = (lg+1)**2 ; nlw = (lej+2)**2
    allocate(lml(nlm), lmm(nlm), ylt(nlm, n1t*n1p))
    ilm = 0
    do ll = 0, lg
       do mm = -ll, ll
          ilm = ilm + 1 ; lml(ilm) = ll ; lmm(ilm) = mm
       end do
    end do
    ip = 0
    do j = 1, nr1
    do jt = 1, n1t
    do jp = 1, n1p
       ip = ip + 1
       ia = (jt-1)*n1p + jp
       ct = xt(jt) ; st = sqrt(1.d0-ct*ct) ; ph = 2.d0*pi*(jp-0.5d0)/n1p
       x1(ip) = r1n(j)*st*cos(ph) ; y1(ip) = r1n(j)*st*sin(ph) ; z1(ip) = r1n(j)*ct
       wa1(ia) = wt(jt)*2.d0*pi/n1p
       w1(ip) = dr1*r1n(j)**2*wa1(ia)
       ir1(ip) = j ; ia1(ip) = ia
       if (j == 1) then
          do ilm = 1, nlm
             ylt(ilm, ia) = ylm(lml(ilm), lmm(ilm), st*cos(ph), st*sin(ph), ct)
          end do
       end if
    end do
    end do
    end do
    allocate(wlm(0:nbox, nlw, -1:1), prod(0:nbox, 0:lpd, 0:lpd))
    do li = 0, lpd
       do ls = 0, lpd
          prod(:,li,ls) = exp(ci*(thi(li)+ths_(ls)))*ui(0:nbox,li)*us(0:nbox,ls) &
               - exp(ci*(thi0(li)+ths0(ls)))*ui0(0:nbox,li)*us0(0:nbox,ls)
       end do
    end do
    write(*,'(a,i9,a,i9,a,f6.1,a,i3,a,i3)') ' 3DW grids : r1 points',n1,' , r2 points',n2, &
         ' , rbox',rbox,' , lg',lg,' , lpd',lpd
  end subroutine setup3dw

  real(dp) function interp(f, x)          ! linear interpolation on the uniform grid r
    real(dp), intent(in) :: f(0:n), x
    integer :: i0
    real(dp) :: t
    i0 = min(int(x/h), n-1)
    t = x/h - i0
    interp = (1.d0-t)*f(i0) + t*f(i0+1)
  end function interp

  ! ===============================================================
  ! BOX3DW : for the current angle (kev), pbox (plane-wave projectile
  ! part, 3D grid) and dbox (distorted-minus-plane projectile part,
  ! partial waves) of  int_{r1<rbox} X(r1) F(r1) ,
  ! F = (C0-1) W(r1) + Delta(r1) ,
  ! Delta(r1) = int Y(r2) [C*(r12)-C0] (1/r12 - u2(r1)) d3r2
  ! ===============================================================
  subroutine box3dw(pbox, dbox, c0)
    complex(dp), intent(out) :: pbox(-1:1), dbox(-1:1), c0
    real(dp) :: k12v(3), k12, gam, dxi, sg, ct, rr, xr, plm(0:60), cfac
    complex(dp) :: nc, chi, cst, a, b, sv(-1:1), sc(-1:1), f, ylk(0:60,-60:60), ss
    complex(dp), allocatable :: wtab(:), yv(:,:), dl(:,:), dlm(:,:,:), yl(:), flm(:)
    real(dp), allocatable :: yre(:), yim(:), wre(:), wim(:)
    real(dp) :: dx, dy, dz, xi, tt, s0, wfac
    integer :: ntab, p1, p2, m, ip, l, ll, mm, ilm, le, me, j, i, it, li, ls, i0
    real(dp) :: ag
    ! ---- C table : w(xi) = 1F1(i g, 1, -i xi)
    k12v = 0.5d0*(ksv - kev)
    k12 = sqrt(sum(k12v**2))
    gam = 1.d0/(2.d0*k12)
    dxi = 0.005d0
    ntab = int(2.d0*k12*(rbox + 11.d0)/dxi) + 4
    allocate(wtab(0:ntab))
    call kummer(gam, dxi, ntab, wtab)
    call csigma(0, gam, sg)
    nc = exp(-pi*gam/2.d0)*sqrt(pi*gam/sinh(pi*gam))*exp(-ci*sg)   ! e^{-pi g/2} Gamma(1-ig)
    c0 = conjg(nc)
    cfac = 1.d0
    if (icheck == 3) cfac = 0.d0
    ! ---- Y(r2) = chi_e^-*(r2) R_2p(r2) Y_1m0(r2) * weight
    allocate(yv(n2,-1:1))
    do ip = 1, n2
       rr = sqrt(x2(ip)**2 + y2(ip)**2 + z2(ip)**2)
       ct = (kev(1)*x2(ip) + kev(2)*y2(ip) + kev(3)*z2(ip))/(ke*rr)
       plm(0) = 1.d0 ; plm(1) = ct
       do l = 1, lej-1
          plm(l+1) = ((2*l+1)*ct*plm(l) - l*plm(l-1))/(l+1)
       end do
       chi = (0.d0,0.d0)
       do l = 0, lej
          chi = chi + (2*l+1)*(-ci)**l*exp(ci*the(l))*ue2(ir2(ip),l)*plm(l)
       end do
       chi = chi/(ke*rr)
       do m = -1, 1
          yv(ip,m) = chi*rp2(ir2(ip))*ylm(1, m, x2(ip), y2(ip), z2(ip))*w2(ip)
       end do
    end do
    ! ---- W_LM(r1) (L <= lej+1) from y_LM(r2) on the fine grid (exact multipoles)
    do le = 0, lej
       do me = -le, le
          ylk(le,me) = ylm(le, me, kev(1), kev(2), kev(3))
       end do
    end do
    allocate(yl(0:n), yre(0:n), yim(0:n), wre(0:n), wim(0:n))
    do m = -1, 1
       do ilm = 1, nlw
          ll = lml(ilm) ; mm = lmm(ilm)
          yl = (0.d0,0.d0)
          do le = max(0,abs(ll-1)), min(lej, ll+1)
             me = m - mm
             if (abs(me) > le) cycle
             ag = (-1)**abs(mm+me)*gaunt(ll,-mm, le,-me, 1,m)
             if (ag == 0.d0) cycle
             yl = yl + (-ci)**le*exp(ci*the(le))*ylk(le,me)*ag*ue(:,le)
          end do
          do i = 1, n
             yl(i) = yl(i)*4.d0*pi/(ke*r(i))*r2p(i)
          end do
          yl(0) = (0.d0,0.d0)
          yre = real(yl*r**2) ; yim = aimag(yl*r**2)
          call wkernel(n, h, r, yre, ll, wre)
          call wkernel(n, h, r, yim, ll, wim)
          wlm(:,ilm,m) = 4.d0*pi/(2*ll+1)*cmplx(wre(0:nbox), wim(0:nbox), dp)
          if (ll == 0) then
             s0 = simpson(n, h, yre) ; xr = simpson(n, h, yim)
             wlm(:,ilm,m) = wlm(:,ilm,m) - u2(0:nbox)*4.d0*pi*cmplx(s0, xr, dp)   ! W_00 Y_00 = monopole - u2 int Y
          end if
       end do
    end do
    ! ---- Delta(r1) : 6D quadrature (skipped for icheck=3)
    allocate(dl(n1,-1:1))
    dl = (0.d0,0.d0)
    if (icheck /= 3) then
!$omp parallel do schedule(dynamic,16) default(shared) &
!$omp private(p1,p2,sv,sc,dx,dy,dz,rr,xi,i0,tt,cst,a,b,m)
       do p1 = 1, n1
          sv = (0.d0,0.d0) ; sc = (0.d0,0.d0)
          do p2 = 1, n2
             dx = x1(p1)-x2(p2) ; dy = y1(p1)-y2(p2) ; dz = z1(p1)-z2(p2)
             rr = sqrt(dx*dx + dy*dy + dz*dz)
             xi = k12*rr + k12v(1)*dx + k12v(2)*dy + k12v(3)*dz
             i0 = int(xi/dxi) ; tt = xi/dxi - i0
             cst = conjg(nc*((1.d0-tt)*wtab(i0) + tt*wtab(i0+1)))
             a = cst - c0
             b = a/rr
             sv(-1) = sv(-1) + b*yv(p2,-1) ; sv(0) = sv(0) + b*yv(p2,0) ; sv(1) = sv(1) + b*yv(p2,1)
             sc(-1) = sc(-1) + a*yv(p2,-1) ; sc(0) = sc(0) + a*yv(p2,0) ; sc(1) = sc(1) + a*yv(p2,1)
          end do
          do m = -1, 1
             dl(p1,m) = sv(m) - u2n(ir1(p1))*sc(m)
          end do
       end do
!$omp end parallel do
    end if
    ! ---- F at the r1 nodes, pbox ; Delta_LM at the radial nodes
    allocate(dlm(nr1, nlm, -1:1))
    dlm = (0.d0,0.d0)
    pbox = (0.d0,0.d0)
    do p1 = 1, n1
       j = ir1(p1)
       tt = r1n(j)/h ; i0 = int(tt) ; tt = tt - i0
       do m = -1, 1
          f = (0.d0,0.d0)
          do ilm = 1, nlw
             f = f + ((1.d0-tt)*wlm(i0,ilm,m) + tt*wlm(i0+1,ilm,m))*ylt(ilm, ia1(p1))
          end do
          f = merge((c0-1.d0), (1.d0,0.d0), icheck /= 3)*f + dl(p1,m)
          pbox(m) = pbox(m) + taper(r1n(j))*w1(p1)*exp(ci*(kx*x1(p1) + ky*y1(p1) + kz*z1(p1)))*f
          if (icheck /= 3) then
             do ilm = 1, nlm
                dlm(j,ilm,m) = dlm(j,ilm,m) + wa1(ia1(p1))*dl(p1,m)*conjg(ylt(ilm, ia1(p1)))
             end do
          end if
       end do
    end do
    ! ---- dbox : partial waves li, ls <= lpd , F_LM on the fine grid r <= rbox
    allocate(flm(0:nbox))
    dbox = (0.d0,0.d0)
    do m = -1, 1
       do ilm = 1, nlm
          ll = lml(ilm) ; mm = lmm(ilm)
          flm = (0.d0,0.d0)
          if (ilm <= nlw) flm = merge((c0-1.d0), (1.d0,0.d0), icheck /= 3)*wlm(:,ilm,m)
          if (icheck /= 3) then
             do i = 0, nbox
                tt = r(i)/dr1 + 0.5d0          ! position in node units (node j at r=(j-0.5)dr1)
                j = int(tt) ; tt = tt - j
                if (j < 1) then
                   flm(i) = flm(i) + dlm(1,ilm,m)
                else if (j >= nr1) then
                   flm(i) = flm(i) + dlm(nr1,ilm,m)
                else
                   flm(i) = flm(i) + (1.d0-tt)*dlm(j,ilm,m) + tt*dlm(j+1,ilm,m)
                end if
             end do
          end if
          do i = 0, nbox
             flm(i) = flm(i)*taper(r(i))
          end do
          if (maxval(abs(flm)) == 0.d0) cycle
          do li = 0, lpd
             do ls = max(abs(li-ll), abs(mm)), min(li+ll, lpd)
                if (mod(li+ls+ll,2) /= 0) cycle
                ag = (-1)**abs(mm)*gaunt(ls,-mm, li,0, ll,mm)
                if (ag == 0.d0) cycle
                ss = csimpson(nbox, h, prod(:,li,ls)*flm)
                dbox(m) = dbox(m) + (4.d0*pi)**2/(ki*ks)*ci**li*(-ci)**ls*sqrt((2*li+1)/(4.d0*pi)) &
                     * ylm(ls, mm, ksv(1), ksv(2), ksv(3))*ag*ss
             end do
          end do
       end do
    end do
    deallocate(wtab, yv, dl, dlm, yl, yre, yim, wre, wim, flm)
  end subroutine box3dw

  real(dp) function taper(x)          ! 1 for x < (1-ftap) rbox , cos^2 ramp to 0 at rbox
    real(dp), intent(in) :: x
    real(dp) :: x0
    x0 = (1.d0-ftap)*rbox
    if (x <= x0) then
       taper = 1.d0
    else if (x >= rbox) then
       taper = 0.d0
    else
       taper = cos(0.5d0*pi*(x-x0)/(rbox-x0))**2
    end if
  end function taper

  complex(dp) function csimpson(nn, hh, f)
    integer, intent(in) :: nn
    real(dp), intent(in) :: hh
    complex(dp), intent(in) :: f(0:nn)
    csimpson = cmplx(simpson(nn, hh, real(f)), simpson(nn, hh, aimag(f)), dp)
  end function csimpson

  ! ---------------------------------------------------------------
  ! M(Q) = < chi_e^- | exp(iQ.r) | R_2p Y_1m0 >
  !      = (4pi)^2 sum (-i)^le i^lam e^{i th_le} Y_le,me(ke) Y*_lam,mu(Q)
  !        * int Y*_le,me Y_lam,mu Y_1,m0 * J(le,lam,Q)
  ! iq = 1 : Q = K (stored J) ; iq = 2 : Q = 0 (lam = 0 only)
  complex(dp) function mmat(m0, qx, qy, qz, iq)
    integer, intent(in) :: m0, iq
    real(dp), intent(in) :: qx, qy, qz
    integer :: le, lam, mu, me, lmaxq
    real(dp) :: b
    complex(dp) :: s
    s = (0.d0,0.d0)
    lmaxq = lej+1
    if (iq == 2) lmaxq = 0
    do le = 0, lej
    do lam = 0, lmaxq
       if (lam < abs(le-1) .or. lam > le+1) cycle
       do mu = -lam, lam
          me = mu + m0
          if (abs(me) > le) cycle
          b = (-1)**abs(me) * gaunt(le,-me, lam,mu, 1,m0)
          if (b == 0.d0) cycle
          s = s + (4.d0*pi)**2 * (-ci)**le * ci**lam * exp(ci*the(le)) &
               * ylm(le, me, kev(1), kev(2), kev(3)) * conjg(ylm(lam, mu, qx, qy, qz)) &
               * b * jrad(le, lam, iq)
       end do
    end do
    end do
    mmat = s
  end function mmat

  ! ---------------------------------------------------------------
  ! PCI factor applied to |T|^2 : 0 none , 1 Gamow N_ee , 2 Ward-Macek
  real(dp) function pci(ipci, ksv, kev)
    integer, intent(in) :: ipci
    real(dp), intent(in) :: ksv(3), kev(3)
    real(dp) :: k12, gam, nee, et, rav
    complex(dp) :: f
    k12 = 0.5d0*sqrt(sum((ksv-kev)**2))
    gam = 1.d0/(2.d0*k12)
    nee = 2.d0*pi*gam/(exp(2.d0*pi*gam)-1.d0)
    select case (ipci)
    case (0)
       pci = 1.d0
    case (1)
       pci = nee
    case default
       et = 0.5d0*(sum(ksv**2)+sum(kev**2))       ! total energy (a.u.)
       rav = pi**2/(16.d0*et)*(1.d0 + 0.627d0/pi*sqrt(et)*log(et))**2
       f = hyp1f1(ci*gam, -2.d0*ci*k12*rav)
       pci = nee*abs(f)**2
    end select
  end function pci

  complex(dp) function hyp1f1(a, z)       ! 1F1(a;1;z) , series
    complex(dp), intent(in) :: a, z
    complex(dp) :: term, s
    integer :: k
    term = (1.d0,0.d0) ; s = term
    do k = 0, 400
       term = term*(a+k)*z/((k+1)**2)
       s = s + term
       if (abs(term) < 1.d-15*abs(s)) exit
    end do
    hyp1f1 = s
  end function hyp1f1

end program ne2p_3dw

! =====================================================================
!  Ne orbitals (Clementi-Roetti) : R_2p on the grid and the screening
!  functions S(r) = int_0^r rho r'^2 + r int_r^inf rho r'  (S -> 1)
! =====================================================================
subroutine orbitals(n, r, r2p, s1s, s2s, s2p)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: n
  real(dp), intent(in) :: r(0:n)
  real(dp), intent(out) :: r2p(0:n), s1s(0:n), s2s(0:n), s2p(0:n)
  real(dp) :: e1(2), e2(4), c11(2), c12(4), c21(2), c22(4), e2p(4), c2p(4)
  real(dp) :: r1s(0:n), r2s(0:n)
  integer :: i, j
  data e1 /9.5735d0, 15.4496d0/, e2 /1.955d0, 2.8462d0, 4.7746d0, 7.7131d0/
  data c11 /0.93093d0, 0.04610d0/, c12 /-0.00085d0, 0.00321d0, -0.00180d0, 0.03537d0/
  data c21 /-0.23171d0, -0.00442d0/, c22 /0.18201d0, 0.66106d0, 0.32372d0, -0.14244d0/
  data e2p /1.47d0, 2.3717d0, 4.4545d0, 9.455d0/, c2p /0.2243d0, 0.51826d0, 0.33902d0, 0.01765d0/
  do i = 0, n
     r1s(i) = 0.d0 ; r2s(i) = 0.d0 ; r2p(i) = 0.d0
     do j = 1, 2
        r1s(i) = r1s(i) + c11(j)*sto(1, e1(j), r(i))
        r2s(i) = r2s(i) + c21(j)*sto(1, e1(j), r(i))
     end do
     do j = 1, 4
        r1s(i) = r1s(i) + c12(j)*sto(2, e2(j), r(i))
        r2s(i) = r2s(i) + c22(j)*sto(2, e2(j), r(i))
        r2p(i) = r2p(i) + c2p(j)*sto(2, e2p(j), r(i))
     end do
  end do
  call screen(n, r, r1s, s1s)
  call screen(n, r, r2s, s2s)
  call screen(n, r, r2p, s2p)
contains
  real(dp) function sto(nn, z, x)
    integer, intent(in) :: nn
    real(dp), intent(in) :: z, x
    real(dp) :: f
    integer :: k
    f = 1.d0
    do k = 2, 2*nn
       f = f*k
    end do
    sto = (2.d0*z)**(nn+0.5d0)/sqrt(f) * x**(nn-1) * exp(-z*x)
  end function sto
end subroutine orbitals

subroutine screen(n, r, rr, s)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: n
  real(dp), intent(in) :: r(0:n), rr(0:n)
  real(dp), intent(out) :: s(0:n)
  real(dp) :: a(0:n), b(0:n), h
  integer :: i
  h = r(1)-r(0)
  a(0) = 0.d0
  do i = 1, n            ! int_0^r rho r'^2
     a(i) = a(i-1) + 0.5d0*h*(rr(i-1)**2*r(i-1)**2 + rr(i)**2*r(i)**2)
  end do
  b(n) = 0.d0
  do i = n-1, 0, -1      ! int_r^inf rho r'
     b(i) = b(i+1) + 0.5d0*h*(rr(i)**2*r(i) + rr(i+1)**2*r(i+1))
  end do
  do i = 0, n
     s(i) = a(i) + r(i)*b(i)
  end do
  s = s/a(n)             ! normalized orbital (a(n) = norm, ~1)
end subroutine screen

! =====================================================================
!  DWAVE : regular solution of u'' = [l(l+1)/r^2 + 2V(r) - k^2] u
!  (Numerov), normalized to u -> sin(kr - l pi/2 - eta ln 2kr + sigma_l
!  + delta_l) with eta = -zas/k, by matching to Coulomb functions F, G
!  (COULFG) at the last two grid points. th = sigma_l + delta_l.
! =====================================================================
subroutine dwave(n, h, r, v, zas, k, l, u, th)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: n, l
  real(dp), intent(in) :: h, r(0:n), v(0:n), zas, k
  real(dp), intent(out) :: u(0:n), th
  real(dp) :: f(0:n), eta, fa(0:l), fpa(0:l), ga(0:l), gpa(0:l)
  real(dp) :: fb(0:l), fpb(0:l), gb(0:l), gpb(0:l), td, dl, amp, sig
  integer :: i, iret, na, i0
  do i = 1, n
     f(i) = l*(l+1)/r(i)**2 + 2.d0*v(i) - k*k
  end do
  ! start where the centrifugal term no longer spoils Numerov :
  ! u = r^(l+1) for r <= (l+1)h (u(0) = 0 for l = 0)
  i0 = l + 1
  do i = 0, i0
     u(i) = r(i)**(l+1)
  end do
  do i = i0, n-1
     u(i+1) = (2.d0*u(i)*(1.d0 + 5.d0*h*h*f(i)/12.d0) - u(i-1)*(1.d0 - h*h*f(i-1)/12.d0)) &
          / (1.d0 - h*h*f(i+1)/12.d0)
     if (abs(u(i+1)) > 1.d200) u(0:i+1) = u(0:i+1)*1.d-200
  end do
  eta = -zas/k
  na = n - 4
  call coulfg(k*r(na), eta, 0, l, fa, fpa, ga, gpa, 1.d-14, iret)
  call coulfg(k*r(n), eta, 0, l, fb, fpb, gb, gpb, 1.d-14, iret)
  td = (u(na)*fb(l) - u(n)*fa(l))/(u(n)*ga(l) - u(na)*gb(l))
  dl = atan(td)
  amp = u(n)/(fb(l)*cos(dl) + gb(l)*sin(dl))
  u = u/amp
  call csigma(l, eta, sig)
  th = sig + dl
end subroutine dwave

subroutine csigma(l, eta, sig)          ! Coulomb phase arg Gamma(l+1+i eta)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: l
  real(dp), intent(in) :: eta
  real(dp), intent(out) :: sig
  integer :: j
  real(dp), parameter :: gE = 0.5772156649015329d0
  sig = -gE*eta
  do j = 1, 200000
     sig = sig + eta/j - atan(eta/j)
  end do
  sig = sig + eta**3/(3.d0*2.d0*200000.d0**2)   ! tail sum (eta/j)^3/3
  do j = 1, l
     sig = sig + atan(eta/j)
  end do
end subroutine csigma

! W(r1) = int f(r2) r<^lam / r>^(lam+1) dr2  (O(n) cumulative sums)
subroutine wkernel(n, h, r, f, lam, w)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: n, lam
  real(dp), intent(in) :: h, r(0:n), f(0:n)
  real(dp), intent(out) :: w(0:n)
  real(dp) :: a(0:n), b(0:n), g1(0:n), g2(0:n)
  integer :: i
  g1(0) = 0.d0 ; g2(0) = 0.d0
  do i = 1, n
     g1(i) = f(i)*r(i)**lam
     g2(i) = f(i)/r(i)**(lam+1)
  end do
  a(0) = 0.d0
  do i = 1, n
     a(i) = a(i-1) + 0.5d0*h*(g1(i-1)+g1(i))
  end do
  b(n) = 0.d0
  do i = n-1, 1, -1
     b(i) = b(i+1) + 0.5d0*h*(g2(i)+g2(i+1))
  end do
  w(0) = 0.d0
  do i = 1, n
     w(i) = a(i)/r(i)**(lam+1) + r(i)**lam*b(i)
  end do
end subroutine wkernel

! =====================================================================
!  utilities : Simpson, spherical Bessel j_l, Y_lm, Gaunt, angles
! =====================================================================
real(kind(1.d0)) function simpson(n, h, f)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: n
  real(dp), intent(in) :: h, f(0:n)
  integer :: i
  real(dp) :: s
  s = f(0) + f(n)
  do i = 1, n-1
     if (mod(i,2) == 1) then
        s = s + 4.d0*f(i)
     else
        s = s + 2.d0*f(i)
     end if
  end do
  simpson = s*h/3.d0          ! n must be even (checked in the main program)
end function simpson

subroutine sphj(lmax, x, j)              ! spherical Bessel j_0..j_lmax(x)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: lmax
  real(dp), intent(in) :: x
  real(dp), intent(out) :: j(0:lmax)
  integer :: l, nst
  real(dp) :: jp, jc, jm, s
  if (x < 1.d-8) then
     j = 0.d0 ; j(0) = 1.d0 ; return
  end if
  if (x > dble(lmax)) then               ! upward recurrence is stable
     j(0) = sin(x)/x
     if (lmax >= 1) j(1) = sin(x)/x**2 - cos(x)/x
     do l = 1, lmax-1
        j(l+1) = (2*l+1)/x*j(l) - j(l-1)
     end do
  else                                   ! Miller downward recurrence
     nst = lmax + 20 + int(x)
     jp = 0.d0 ; jc = 1.d-30
     do l = nst, 1, -1
        jm = (2*l+1)/x*jc - jp
        jp = jc ; jc = jm
        if (l-1 <= lmax) j(l-1) = jc
        if (abs(jc) > 1.d200) then
           jc = jc*1.d-200 ; jp = jp*1.d-200 ; j = j*1.d-200
        end if
     end do
     s = (sin(x)/x)/j(0)
     j = j*s
  end if
end subroutine sphj

subroutine angles(x, y, z, th, ph)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), intent(in) :: x, y, z
  real(dp), intent(out) :: th, ph
  th = atan2(sqrt(x*x+y*y), z)
  ph = atan2(y, x)
end subroutine angles

! complex spherical harmonic Y_lm of the direction (x,y,z) (Condon-Shortley)
complex(kind(1.d0)) function ylm(l, m, x, y, z)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: l, m
  real(dp), intent(in) :: x, y, z
  real(dp), parameter :: pi = 3.141592653589793d0
  real(dp) :: th, ph, ct, p, pm, pmm, pll, fact, somx2, nrm
  integer :: am, i, ll
  am = abs(m)
  if (am > l) then
     ylm = (0.d0,0.d0) ; return
  end if
  th = atan2(sqrt(x*x+y*y), z) ; ph = atan2(y, x)
  ct = cos(th)
  ! normalized associated Legendre (includes Condon-Shortley phase)
  somx2 = sqrt(max(0.d0,(1.d0-ct)*(1.d0+ct)))
  ! Pbar_mm = (-1)^m sqrt((2m+1)!!/(2m)!!/(4pi)) sin^m
  pmm = sqrt(1.d0/(4.d0*pi))
  do i = 1, am
     pmm = -pmm*sqrt((2.d0*i+1.d0)/(2.d0*i))*somx2
  end do
  if (l == am) then
     p = pmm
  else
     pm = pmm*ct*sqrt(2.d0*am+3.d0)
     if (l == am+1) then
        p = pm
     else
        do ll = am+2, l
           pll = sqrt((4.d0*ll*ll-1.d0)/(ll*ll-am*am)) * (ct*pm - &
                sqrt(((ll-1.d0)**2-am*am)/(4.d0*(ll-1.d0)**2-1.d0))*pmm)
           pmm = pm ; pm = pll
        end do
        p = pm
     end if
  end if
  nrm = p
  ylm = nrm*exp(cmplx(0.d0, am*ph, dp))
  if (m < 0) ylm = (-1)**am * conjg(ylm)
end function ylm

! Gaunt : int Y_l1m1 Y_l2m2 Y_l3m3 dOmega
real(kind(1.d0)) function gaunt(l1, m1, l2, m2, l3, m3)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: l1, m1, l2, m2, l3, m3
  real(dp), parameter :: pi = 3.141592653589793d0
  real(dp), external :: threej
  gaunt = 0.d0
  if (m1+m2+m3 /= 0) return
  if (mod(l1+l2+l3,2) /= 0) return
  if (l3 < abs(l1-l2) .or. l3 > l1+l2) return
  gaunt = sqrt((2*l1+1.d0)*(2*l2+1.d0)*(2*l3+1.d0)/(4.d0*pi)) &
       * threej(l1,l2,l3,0,0,0) * threej(l1,l2,l3,m1,m2,m3)
end function gaunt

! Wigner 3j (Racah formula, log-factorials)
real(kind(1.d0)) function threej(j1, j2, j3, m1, m2, m3)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: j1, j2, j3, m1, m2, m3
  integer :: k, kmin, kmax
  real(dp) :: s, lt
  threej = 0.d0
  if (m1+m2+m3 /= 0) return
  if (abs(m1) > j1 .or. abs(m2) > j2 .or. abs(m3) > j3) return
  if (j3 < abs(j1-j2) .or. j3 > j1+j2) return
  lt = 0.5d0*(lf(j1+j2-j3) + lf(j1-j2+j3) + lf(-j1+j2+j3) - lf(j1+j2+j3+1) &
       + lf(j1+m1) + lf(j1-m1) + lf(j2+m2) + lf(j2-m2) + lf(j3+m3) + lf(j3-m3))
  kmin = max(0, j2-j3-m1, j1-j3+m2)
  kmax = min(j1+j2-j3, j1-m1, j2+m2)
  s = 0.d0
  do k = kmin, kmax
     s = s + (-1)**k * exp(lt - lf(k) - lf(j1+j2-j3-k) - lf(j1-m1-k) - lf(j2+m2-k) &
          - lf(j3-j2+m1+k) - lf(j3-j1-m2+k))
  end do
  threej = (-1)**abs(j1-j2-m3) * s
contains
  real(dp) function lf(nn)
    integer, intent(in) :: nn
    lf = log_gamma(dble(nn)+1.d0)
  end function lf
end function threej

! icheck=2 : with V = -1/r the distorted wave must be the Coulomb function F_l
subroutine coulomb_check(n, h, r, v, k, lm)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: n, lm
  real(dp), intent(in) :: h, r(0:n), v(0:n), k
  real(dp) :: u(0:n), th, sig, fc(0:lm), fcp(0:lm), gc(0:lm), gcp(0:lm), dmax
  integer :: l, i, iret
  write(*,'(a)') ' l , theta_l , sigma_l , max|u-F|  (r = 0.5 .. rmax)'
  do l = 0, lm
     call dwave(n, h, r, v, 1.d0, k, l, u, th)
     call csigma(l, -1.d0/k, sig)
     dmax = 0.d0
     do i = 100, n, 50
        call coulfg(k*r(i), -1.d0/k, 0, l, fc, fcp, gc, gcp, 1.d-14, iret)
        dmax = max(dmax, abs(u(i)-fc(l)))
     end do
     write(*,'(i3,2f12.7,es12.3)') l, th, sig, dmax
  end do
end subroutine coulomb_check

! =====================================================================
!  KUMMER : w(xi) = 1F1(i g, 1, -i xi) on xi = j*dxi, j = 0..ntab
!  series for xi <= 0.5 , then RK4 on  xi w'' + (1 + i xi) w' - g w = 0
! =====================================================================
subroutine kummer(g, dxi, ntab, w)
  implicit none
  integer, parameter :: dp = kind(1.d0)
  real(dp), intent(in) :: g, dxi
  integer, intent(in) :: ntab
  complex(dp), intent(out) :: w(0:ntab)
  complex(dp), parameter :: ci = (0.d0,1.d0)
  complex(dp) :: y1, y2, k1(2), k2(2), k3(2), k4(2), a
  real(dp) :: x, hs, x0
  integer :: j, js, nsub, jst
  a = ci*g
  jst = int(0.5d0/dxi)
  do j = 0, jst
     call ser(j*dxi, y1, y2)
     w(j) = y1
  end do
  x0 = jst*dxi
  call ser(x0, y1, y2)
  nsub = 4 ; hs = dxi/nsub ; x = x0
  do j = jst+1, ntab
     do js = 1, nsub
        call rhs(x, y1, y2, k1)
        call rhs(x+0.5d0*hs, y1+0.5d0*hs*k1(1), y2+0.5d0*hs*k1(2), k2)
        call rhs(x+0.5d0*hs, y1+0.5d0*hs*k2(1), y2+0.5d0*hs*k2(2), k3)
        call rhs(x+hs, y1+hs*k3(1), y2+hs*k3(2), k4)
        y1 = y1 + hs/6.d0*(k1(1)+2.d0*k2(1)+2.d0*k3(1)+k4(1))
        y2 = y2 + hs/6.d0*(k1(2)+2.d0*k2(2)+2.d0*k3(2)+k4(2))
        x = x + hs
     end do
     w(j) = y1
  end do
contains
  subroutine rhs(x, u, up, d)
    real(dp), intent(in) :: x
    complex(dp), intent(in) :: u, up
    complex(dp), intent(out) :: d(2)
    d(1) = up
    d(2) = -((1.d0 + ci*x)*up - g*u)/x
  end subroutine rhs
  subroutine ser(x, u, up)            ! series of 1F1(a,1,z), z = -i x, and d/dx
    real(dp), intent(in) :: x
    complex(dp), intent(out) :: u, up
    complex(dp) :: term, z, dterm
    integer :: k
    z = -ci*x
    term = (1.d0,0.d0) ; u = term ; up = (0.d0,0.d0)
    do k = 0, 200
       term = term*(a+k)*z/((k+1)**2)
       u = u + term
       up = up + term*(k+1)/z*(-ci)
       if (abs(term) < 1.d-17) exit
    end do
    if (x == 0.d0) up = -ci*a
  end subroutine ser
end subroutine kummer

subroutine gauleg(nn, x, w)            ! Gauss-Legendre nodes/weights on [-1,1]
  implicit none
  integer, parameter :: dp = kind(1.d0)
  integer, intent(in) :: nn
  real(dp), intent(out) :: x(nn), w(nn)
  integer :: i, j, it
  real(dp) :: z, z1, p1, p2, p3, pp
  do i = 1, (nn+1)/2
     z = cos(3.141592653589793d0*(i-0.25d0)/(nn+0.5d0))
     do it = 1, 100
        p1 = 1.d0 ; p2 = 0.d0
        do j = 1, nn
           p3 = p2 ; p2 = p1
           p1 = ((2*j-1)*z*p2 - (j-1)*p3)/j
        end do
        pp = nn*(z*p1 - p2)/(z*z - 1.d0)
        z1 = z ; z = z1 - p1/pp
        if (abs(z-z1) < 1.d-15) exit
     end do
     x(i) = -z ; x(nn+1-i) = z
     w(i) = 2.d0/((1.d0-z*z)*pp*pp) ; w(nn+1-i) = w(i)
  end do
end subroutine gauleg
