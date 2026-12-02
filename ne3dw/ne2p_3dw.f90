! =====================================================================
!  NE2P_3DW : (e,2e) on Ne 2p in the three-body distorted wave (3DW)
!  approximation, partial-wave method, atomic units.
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
  namelist /inp/ ei, ee, eio, es_fix, ths, phs, rmax, h, lproj, lej, ipci, iproj, &
       icheck, nang, ath0, ath1, outfile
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
  write(11,'(a)') '# theta_e(deg)  TDCS(3DW or DW+PCI)  TDCS(Born: PW projectile, DW ejected, same PCI)  PCI factor'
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
