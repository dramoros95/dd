c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! FUNCTIONS !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	function G(n,b,ar0)
	implicit doubleprecision (a-h)
	implicit complex*16 (o-z)
	as1=0.d0
	do k=1,n+1
	i=k-1
	as1=as1+(fac(n)/fac(i))*(b*ar0)**i
	end do
	G=(dexp(-b*ar0)/(b**(n+1)))*as1
	end 
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 2S !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	function t2S(az,akx,aky,akz,akex,akey,akez)
	implicit doubleprecision (a-h)
	implicit complex*16 (o-z)
	dimension e1s(2),e2s(4),a1s(2),a2s(4)
	data e1s/9.57350d0,15.4496d0/,
	1e2s/1.955d0,2.8462d0,4.7746d0,7.7131d0/,
	1a1s/-0.23171d0,-0.00442d0/,
	1a2s/0.18201d0,0.66106d0,0.32372d0,-0.14244d0/
	som2s=(0.0d00,0.0d00)
	do i=1,2
	do j=1,4
	tNe2s=a1s(i)*tcs(e1s(i),az,akx,aky,akz,akex,akey,akez,2)
     $*fa(e1s(i),0)+a2s(j)*tcs(e2s(j),az,akx,aky,akz,akex,akey,akez,2)
     $*fa(e2s(j),0)
      som2s=som2s+tNe2s
	enddo
	enddo
	t2s=som2s
	return
	end	

C-------------------- 2P 1CW --------------------------
      function t2p(az,akx,aky,akz,akex,akey,akez,am)
	implicit doubleprecision (a-h)
  	implicit complex*16 (o-z)
	dimension e2p(4),a2p(4)
	data e2p/1.47d0,2.37170d0,4.4545d0,9.455d0/
	data a2p/0.2243d0,0.51826,0.33902d0,0.01765/
	som2p=(0.0d00,0.0d00)
	do i=1,4
	tNe2p=a2p(i)*tcp(e2p(i),az,akx,aky,akz,akex,akey,akez,2,am)
     $*fa(e2p(i),1)
      som2p=som2p+tNe2p
	enddo
	t2p=som2p
	return
	end
C-------------------------------------------------------
      function fr2p(ax)
	implicit double precision (a-h)
      implicit complex*16 (o-z)
	dimension al(4),ap(4)
	data al/1.47d0,2.3717d0,4.4545d0,9.455d0/
	data ap/0.2243d0,0.51826d0,0.33902d0,0.01765d0/
	asom1=0.d0
	do i=1,4
	a2p=ap(i)*fa(al(i),1)*ax*dexp(-al(i)*ax)
	asom1=asom1+a2p
	enddo
	fr2p=asom1
	return
	end
c!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! CHARGE VARIABLE !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	function az1s(ar0)
	implicit doubleprecision (a-h)
	implicit complex*16 (o-z)
	dimension e1s(2),e2s(4),a1s(2),a2s(4)
	data e1s/9.57350d0,15.4496d0/,
	1e2s/1.95500d0,2.84620d0,4.7746d0,7.7131d0/,
	1a1s/0.93093d0,0.04610d0/,
	1a2s/-0.00085d0,0.00321d0,-0.00180d0,0.03537d0/

	as1s1s=0
	do i=1,2
	do j=1,2
	c11= e1s(i)+e1s(j)
	f = fac(2)/(c11**3.d0) - g(2,c11,ar0) + ar0*g(1,c11,ar0)
	as1s1s = as1s1s + f*a1s(i)*a1s(j)*fa(e1s(i),0)*fa(e1s(j),0)
	enddo 
	enddo 

	as2s2s=0
 	do i=1,4
	do j=1,4
	c11=e2s(i)+e2s(j)
	f=fac(4)/(c11**5.d0)-g(4,c11,ar0) + ar0*g(3,c11,ar0)
	as2s2s=as2s2s+f*a2s(i)*a2s(j)*fa(e2s(i),1)*fa(e2s(j),1)
	enddo 
	enddo

	as1s2s=0
	do i=1,2
	do j=1,4
	c11= e1s(i)+e2s(j)
	a11 = a1s(i)*a2s(j)

	f=fac(3)/(c11**4.d0) - g(3,c11,ar0) + ar0*g(2,c11,ar0)
	as1s2s=as1s2s+f*a1s(i)*a2s(j)*fa(e1s(i),0)*fa(e2s(j),1)
	enddo 
	enddo

	az1s=as1s1s+as2s2s+2.d0*as1s2s 

	end


	function az2s(ar0)
	implicit doubleprecision (a-h)
	implicit complex*16 (o-z)
	dimension e1s(2),e2s(4),a1s(2),a2s(4)
	data e1s/9.57350d0,15.4496d0/,
	1e2s/1.955d0,2.8462d0,4.7746d0,7.7131d0/,
	1a1s/-0.23171d0,-0.00442d0/,
	1a2s/0.18201d0,0.66106d0,0.32372d0,-0.14244d0/

	as1s1s=0.d0
	do i=1,2
	do j=1,2
	c11=e1s(i)+e1s(j)
	a11 =a1s(i)*a1s(j)

	f=(fac(2)/c11**3.d0) - g(2,c11,ar0) + ar0*g(1,c11,ar0)
	as1s1s=as1s1s+f*a1s(i)*a1s(j)*fa(e1s(i),0)*fa(e1s(j),0)
	enddo 
	enddo 

	as2s2s=0.d0
 	do i=1,4
	do j=1,4
	c11=e2s(i)+e2s(j)
	a11=a2s(i)*a2s(j)

	f=(fac(4)/c11**5.d0) - g(4,c11,ar0) + ar0*g(3,c11,ar0)
	as2s2s=as2s2s+f*a2s(i)*a2s(j)*fa(e2s(i),1)*fa(e2s(j),1)
	enddo 
	enddo

	as1s2s=0.d0
	do i=1,2
	do j=1,4
	c11=e1s(i)+e2s(j)
	f=(fac(3)/c11**4.d0)-g(3,c11,ar0)+ar0*g(2,c11,ar0)
	as1s2s=as1s2s+f*a1s(i)*a2s(j)*fa(e1s(i),0)*fa(e2s(j),1)
	enddo 
	enddo

	az2s=as1s1s+as2s2s+2.d0*as1s2s 

	end


	function az2p(ar0)
	implicit doubleprecision (a-h)
 	implicit complex*16 (o-z)
	dimension e2p(4),a2p(4)
	data e2p/1.47d0,2.37170d0,4.4545d0,9.455d0/,
	1a2p/0.2243d0,0.51826,0.33902d0,0.01765/

	as2p2p=0.d0
	do i=1,4
	do j=1,4
	c11=e2p(i)+e2p(j)
	f=(fac(4)/c11**5)-g(4,c11,ar0)+ar0*g(3,c11,ar0)
	as2p2p=as2p2p+f*a2p(i)*a2p(j)*fa(e2p(i),1)*fa(e2p(j),1)
	enddo 
	enddo 

	az2p=as2p2p

	end
	function f1s1s(a,b,ak)
 	 implicit doubleprecision (a-h)
 	implicit complex*16(o-z)
	agam=a+b
	ac1=fa(a,0)
	ac2=fa(b,0)

	f1s1s=ac1*ac2*(2.d0)*(agam/(agam**2+ak**2)**2)
	return
	end
	Function azw2p(ar0)
  	implicit doubleprecision (a-h)
 	implicit complex*16(o-z)

	azw=10.d0-(2.d0*az1s(ar0)+2.d0*az2s(ar0)+5.d0*az2p(ar0))
	azw2p=azw
	end
	function tcn(adx,ady,adz,akx,aky,akz,l,am)
	implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
	dimension aw(500),dx(500)
	nleg=10
      call GAULEG(-1.d0,1.d0,dx,aw,nleg,2d-16)            


      api=dacos(-1.d0)
	xi=(0.d0,1.d0)
	xii=(0.d0,-1.d0)

	ari=0.d0
	arf=4.d0

	eti=0.d0
	etf=api

	hii=0.d0
	hif=2*api

	qs=(0.d0,0.d0)
	do i=1,nleg
	do j=1,nleg
	do k=1,nleg

	ar=(arf/2.d0)*(dx(i)+1.d0)
	et=(etf/2.d0)*(dx(j)+1.d0)
	hi=(hif/2.d0)*(dx(k)+1.d0)

	arx=ar*dcos(hi)*dsin(et)
	ary=ar*dsin(hi)*dsin(et)
	arz=ar*dcos(et)

	ak=dsqrt(akx*akx+aky*aky+akz*akz)

	akr=akx*arx+aky*ary+akz*arz
	adr=adx*arx+ady*ary+adz*arz
	amkr=ak*ar


	qN1=1.d0/(dsqrt((2*api))**3)
	b1=1.d0/ak
	b2=azw2p(ar)/ak

	
	tz1=1.d0-xi*b1
	tz2=1.d0-xi*b2
	ze1=xi*b1
	ze2=xi*b2
	zz=(1.d0,0.d0)
	zi=xi*(akr+amkr)


	phic1=qN1*cdexp(-xi*akr)*dexp(api*b1/2.d0)*uc(tz1)*uf1(ze1,zz,zi)
	phic2=qN1*cdexp(-xi*akr)*dexp(api*b2/2.d0)*uc(tz2)*uf1(ze2,zz,zi)
	phic=phic2-phic1
c	ay00=1.d0/dsqrt(4.d0*api)
	his=fr2p(ar)
	ax=dcos(et)
	ay=hi
	qylm= ylm(l,am,ax,ay)


	tf=phic*his*cdexp(xi*adr)*qylm

	qs=qs+aw(i)*aw(j)*aw(k)*dsin(et)*ar*ar*(arf/2.d0)
     $*(etf/2.d0)*(hif/2.d0)*tf	 
	enddo
	enddo
	enddo
	tcn=qs
	end

CCCCCCCCCCCCCCCCCCC	
C .............................. FUNCTIONS ..............................
C----------------- Distorded wave Without Transfer ------- ---------
	Function t2pDW0(avs,akex,akey,akez,l1,am1,d,imax)
	Implicit DoublePrecision (a-h)
	Implicit Complex*16 (o-z)
	Dimension au(9000),aw(9000),aq(9000),avs(9000)
	common /cv/ ivar
	parameter(lpmax=15)
      Dimension fc(lpmax+1),fcp(lpmax+1)
      Dimension gc(lpmax+1),gcp(lpmax+1)
      Dimension ffc(lpmax+1),ffcp(lpmax+1)
      Dimension ggc(lpmax+1),ggcp(lpmax+1)
C------------------------ CONSTANTS -----------------------
	xi=(0.d00,1.d00)
	api=dacos(-1.d0)
	az=1.d0
	ak0=0.d0
C----------------------------------------------------------
 	ake=dsqrt(akex**2+akey**2+akez**2)
 	call angletf(akex,akey,akez,atke,afke)
	athke=dcos(atke)
C-----------------------------------------------------------
	h=d/imax
	ay=-az/ake
	akd=ake*d
	akdd=ake*(d-h)
	minl=0
	maxl=lpmax
	CALL COULFG(akd,ay,minl,maxl,FC,FCP,GC,GCP,AC,IRET)
	CALL COULFG(akdd,ay,minl,maxl,FFC,FFCP,GGC,GGCP,AC,IRET) 
C------------------------------------------------------------  
	call awp(l1,ake,d,imax,avs,aw)
	call FOXGOD(l1,d,imax,aw,au)		
C----------------- Cl et N constant de Normalisation ---------------
     	aup=(au(imax+1) - au(imax-1))/2./h/ake 
	ql1=au(imax)*FCP(l1+1)-aup*FC(l1+1)
	ql2=aup*(GC(l1+1)+xi*FC(l1+1))-au(imax)*(GCP(l1+1)+xi*FCP(l1+1))

      qcl=ql1/ql2
	qN=(FC(l1+1)+qcl*(GC(l1+1)+xi*FC(l1+1)))/au(imax) 
	aNs=qN*dconjg(qN)
	aaN=dsqrt(aNs)

C------------------------ D�phasage -----------------------------
	deltaL=datan((FFC(l1+1)*au(imax)-FC(l1+1)*au(imax-1))
     $/(GGC(l1+1)*au(imax)-GC(l1+1)*au(imax-1)))

 
	if (deltaL.gt.api) then
	dlt=deltaL-api
	goto 80
	else
	dlt=deltaL
80	endif

C----------------------------------------------------------------

c	som=(0.d0,0.d0)
      
c	aq(0)=0.0d0
	do i=0,imax
	ar=	h*i
	aq(i)=au(i)*fr2p(ar)*ar 
	enddo

c	call atrapeze(aq,imax,d,ares)
c	call simpsonr (ares,aq,imax,0.d0,d)
	call trap (ares,aq,imax,0.d0,d) 

      dll=dlt
c	print*,ares																													 
	ylmke=ylm(l1,am1,athke,afke)	
	xc=ylmke*((-xi)**l1)*dconjg(qN) 
c      *cdexp(xi*dll)*aaN 
	q2=xc*ares
   		

c	som=som+q2
c						   
	aN1=dsqrt(2./api)/ake
	t2pDW0=aN1*q2 
c      print*,t2pDW0
	
	end
C.	
C----------------- Distorded wave With Transfer ------- ---------
C.
	Function t2pDW(avs,adx,ady,adz,akex,akey,akez,lf,l1,am1,d,imax)
	Implicit DoublePrecision (a-h)
	Implicit Complex*16 (o-z)
	Dimension au(9000),aw(9000),aq(9000),avs(9000)
	common /cv/ ivar
	parameter(lpmax=15)
      Dimension fc(lpmax+1),fcp(lpmax+1)
      Dimension gc(lpmax+1),gcp(lpmax+1)
      Dimension ffc(lpmax+1),ffcp(lpmax+1)
      Dimension ggc(lpmax+1),ggcp(lpmax+1)
C------------------------ CONSTANTS -----------------------
	xi=(0.d00,1.d00)
	api=dacos(-1.d0)
	az=1.d0
	ak0=0.d0
C----------------------------------------------------------

	ad=dsqrt(adx**2+ady**2+adz**2)
 	ake=dsqrt(akex**2+akey**2+akez**2)
	call angletf(adx,ady,adz,atk,afk)
 	call angletf(akex,akey,akez,atke,afke)
 	athk=dcos(atk)
	athke=dcos(atke)

C-----------------------------------------------------------

	h=d/imax
	ay=-az/ake
	akd=ake*d
	akdd=ake*(d-h)
	minl=0
	maxl=lpmax
	CALL COULFG(akd,ay,minl,maxl,FC,FCP,GC,GCP,AC,IRET)
	CALL COULFG(akdd,ay,minl,maxl,FFC,FFCP,GGC,GGCP,AC,IRET) 
 

C------------------------------------------------------------

C---------------------- Boucle de "l"--------------------------	 
	som=(0.0d00,0.0d00)
	do l=0,lf
	ll1=2*l+1

	al=real(l)
	al1=real(l1)

  
	call awp(l,ake,d,imax,avs,aw)
	call FOXGOD(l,d,imax,aw,au)
	
C----------------- Cl et N constant de Normalisation ---------------
     	aup=(au(imax+1) - au(imax-1))/2./h/ake	
	      ql1=au(imax)*FCP(l+1)-aup*FC(l+1)
	ql2=aup*(GC(l+1)+xi*FC(l+1))-au(imax)*(GCP(l+1)+xi*FCP(l+1))
            qcl=ql1/ql2
	qN=(FC(l+1)+qcl*(GC(l+1)+xi*FC(l+1)))/au(imax) 
	        aNs=qN*dconjg(qN)
	        aaN=dsqrt(aNs)
C------------------------ Déphasage -----------------------------
	deltaL=datan((FFC(l+1)*au(imax)-FC(l+1)*au(imax-1))
     $           /(GGC(l+1)*au(imax)-GC(l+1)*au(imax-1)))
	if (deltaL.gt.api) then
	    dlt=deltaL-api
	goto 80
	else
	    dlt=deltaL
80	endif
 
C----------------------------------------------------------------
	lmin=dabs(al-al1)
	lmax=l+l1

C------------------------ Boucle de " l' " --------------------------     	
	do lp=lmin,lmax
	alp=real(lp)	
C.        
C.		La Fonction / Integrale par TRAP
C.

c	aq(0)=0.0d0
	do i=0,imax
	ar=	h*i
	adr=ad*ar
	aq(i)=au(i)*fr2p(ar)*asphv(lp,adr)*ar

c	print*,aq(i)
	enddo
c	stop
c	call atrapeze(aq,imax,d,ares)
c      call simpsonr (ares,aq,imax,0.d0,d)
	call trap (ares,aq,imax,0.d0,d) 



C------------------------ Boucle de " m " -------------------------- 																												 
	do im=1,ll1
	am=-l+(im-1.)
	amp=-am-am1
C.
C. Les Ylm
C.
	ylmk=dconjg(ylm(lp,amp,athk,afk))
	ylmke=dconjg(ylm(l,am,athke,afke))
      dll=dlt
C.
C. Les Symboles 3j
	a3jj = alm(al,al1,alp,am,am1,amp)
c	print*,a3jj
C.  La Fonction final et la somme	
	xc=ylmke*ylmk*((-xi)**l)*((xi)**lp)*a3jj*dconjg(qN)
c     $*cdexp(xi*dll)*aaN 
	q2=xc*ares
c	print*,qN
c	stop
      som=som+q2

      enddo 
	enddo
  	enddo
	
c						   
	aN1=dsqrt(32.*api)/ake
 

	t2pDW=aN1*som

	return
	end
C . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .  . . . . . . . .  . . . . . . . . . . . . . .
	Function TSDW(avs,adx,ady,adz,akex,akey,akez,lf,l1,am1,d,imax,nn)
	Implicit DoublePrecision (a-h)
	Implicit Complex*16 (o-z)
	Dimension au(9000),aw(9000),aq(9000),avs(9000)
	common /cv/ ivar
	parameter(lpmax=15)
      Dimension fc(lpmax+1),fcp(lpmax+1)
      Dimension gc(lpmax+1),gcp(lpmax+1)
      Dimension ffc(lpmax+1),ffcp(lpmax+1)
      Dimension ggc(lpmax+1),ggcp(lpmax+1)
C------------------------ CONSTANTS -----------------------
	xi=(0.d00,1.d00)
	api=dacos(-1.d0)
	az=1.d0
	ak0=0.d0
	alpha=0.005d00
C----------------------------------------------------------

	ad=dsqrt(adx**2+ady**2+adz**2)
 	ake=dsqrt(akex**2+akey**2+akez**2)
	call angletf(adx,ady,adz,atk,afk)
 	call angletf(akex,akey,akez,atke,afke)
 	athk=dcos(atk)
	athke=dcos(atke)

C-----------------------------------------------------------

	h=d/imax
	ay=-az/ake
	akd=ake*d
	akdd=ake*(d-h)
	minl=0
	maxl=lpmax
	CALL COULFG(akd,ay,minl,maxl,FC,FCP,GC,GCP,AC,IRET)
	CALL COULFG(akdd,ay,minl,maxl,FFC,FFCP,GGC,GGCP,AC,IRET) 
 

C------------------------------------------------------------

C---------------------- Boucle de "l"--------------------------	 
	som=(0.0d00,0.0d00)
	do l=0,lf
	ll1=2*l+1

	al=real(l)
	al1=real(l1)

  
	call awp(l,ake,d,imax,avs,aw)
	call FOXGOD(l,d,imax,aw,au)
	
C----------------- Cl et N constant de Normalisation ---------------
     	aup=(au(imax+1) - au(imax-1))/2./h/ake	
	      ql1=au(imax)*FCP(l+1)-aup*FC(l+1)
	ql2=aup*(GC(l+1)+xi*FC(l+1))-au(imax)*(GCP(l+1)+xi*FCP(l+1))
            qcl=ql1/ql2
	qN=(FC(l+1)+qcl*(GC(l+1)+xi*FC(l+1)))/au(imax) 
	        aNs=qN*dconjg(qN)
	        aaN=dsqrt(aNs)
C------------------------ Déphasage -----------------------------
	deltaL=datan((FFC(l+1)*au(imax)-FC(l+1)*au(imax-1))
     $           /(GGC(l+1)*au(imax)-GC(l+1)*au(imax-1)))
	if (deltaL.gt.api) then
	    dlt=deltaL-api
	goto 80
	else
	    dlt=deltaL
80	endif
 
C----------------------------------------------------------------
	lmin=dabs(al-al1)
	lmax=l+l1

C------------------------ Boucle de " l' " --------------------------     	
	do lp=lmin,lmax
	alp=real(lp)	
C.        
C.		La Fonction / Integrale par TRAP
C.

c	aq(0)=0.0d0
	do i=0,imax
	ar=	h*i
	adr=ad*ar
	aq(i)=au(i)*dexp(-alpha*ar) *asphv(lp,adr)*ar*(1/(ar**nn))

c	print*,aq(i)
	enddo
c	stop
c	call atrapeze(aq,imax,d,ares)
c      call simpsonr (ares,aq,imax,0.d0,d)
	call trap (ares,aq,imax,0.d0,d) 



C------------------------ Boucle de " m " -------------------------- 																												 
	do im=1,ll1
	am=-l+(im-1.)
	amp=-am-am1
C.
C. Les Ylm
C.
	ylmk=dconjg(ylm(lp,amp,athk,afk))
	ylmke=dconjg(ylm(l,am,athke,afke))
      dll=dlt
C.
C. Les Symboles 3j
	a3jj = alm(al,al1,alp,am,am1,amp)
c	print*,a3jj
C.  La Fonction final et la somme	
	xc=ylmke*ylmk*((-xi)**l)*((xi)**lp)*a3jj*dconjg(qN)
c     $*cdexp(xi*dll)*aaN 
	q2=xc*ares
c	print*,qN
c	stop
      som=som+q2

      enddo 
	enddo
  	enddo
	
c						   
	aN1=dsqrt(32.*api)/ake
 

	TSDW=aN1*som

	return
	end

C---------------------------------------------------------------
	SUBROUTINE FOXGOD(l,b,ib,aw,au)
      implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
	Dimension au(5000),aw(5000)

     	h=b/ib

      au(0)=0.d0
      au(1)=(h)**(l+1.d0)
	au(2)=(2.d0*h)**(l+1.d0)
		 
      DO   i=2,ib

      au(i+1)=(2.D0*au(i)-au(i-1)-h*h/12.D0*(10.D0*aw(i)*au(i)+aw(i-1)
     $*au(i-1)))/(1.d0+h*h/12.d0*aw(i+1))
	end do
c 10      CONTINUE
	end
C--------------------------------------------------------------
	SUBROUTINE awp(l,ake,b,ib,avs,aw)
      implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
	Dimension aw(5000),avs(5000)
c	ae=(ake**2)/2.
	a=27.d0/16.d0
	h=b/ib
	do i=1,ib+1
	ar=h*i

c 	azz=1.d0+(1.d0+a*ar)*dexp(-2.d0*a*ar)
c	av=-azw2p(ar)/ar
	aw(i)=-l*(l+1.d0)/(ar**2)-2.d0*avs(i)+ake*ake

	enddo

	end
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      subroutine avstatique(avs,d,imax)
      implicit doubleprecision (a-h)            
      implicit complex*16 (o-z)  
      dimension avs(5000)

	h=d/imax

      do k=1,imax+1
      ax=h*k
      avs(k)=-azw2p(ax)/ax
      enddo

      return 
      end
C -----------------------------------------------------------
      subroutine trap (ayrt,ayt,nt,axit,axft)
c     calcul d'integrale y(x) par la m�thode du trap�ze
c     entre xi et xf 
      implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
      dimension ayt(9000)    !!,axt(1000)
c      n1t=nt
c      axt(0)=axit
      h1t=(axft-axit)/nt
c      do 10 i=1,n1t
c      xt(i)=xt(1)+(i-1)*h1t
c  10  continue
      ainteg=0.
      do 20 k=1,(nt-1)
      aintt=h1t*(ayt(k+1)+ayt(k))/2.
      ainteg=ainteg+aintt
c	print*,ayt(0),2222
c	stop
  20  continue
      ayrt=ainteg
      return
      end

C ------------------ SUBROUTINE TRAPEZ ---------------------
	subroutine atrapeze(aq,imax,d,ares)
	implicit doubleprecision(a-h)
 	implicit complex*16(o-z)
	dimension	aq(4000)
	h=d/imax 
	ares=0.d0
	do i=1,imax
 	atr=(aq(i)+aq(i+1))*h/2.
	ares=ares+atr
	enddo
	return 
	end
C ------------------ SUBROUTINE SIMPSON --------------------
      subroutine simpsonr(ayr,ay,n1,axi,axf)
c     calcul d'integrale y(x) par la m�thode de simpson
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      dimension ay(9000)      !!!!!,ax(10000)
c      ax(0)=axi
c	ay(0)=0.d0
c      n1=n
      h=(axf-axi)/n1
c      do 10 i=0,n1
c      ax(i)=axi+i*h
c  10  continue
      ainteg=0.
      do 20 k=1,n1/2
c      k=2*j-1
c      aint=h*(ay(k)+4.*ay(k+1)+ay(k+2))/3.
      aint=h*(2.*ay(2*k)+4.*ay(2*k-1))
      ainteg=ainteg+aint
  20  continue
      ayr=(ainteg+h*ay(0)-h*ay(n1))/3.		 
      return
      end
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
     
      subroutine angletf(adx,ady,adz,atk,afk)
      implicit double precision (a-h)		 
      implicit complex*16 (o-z)  
	api=dacos(-1.d0) 
	ak0=0.d0

  	ak=dsqrt(adx**2+ady**2+adz**2)

      if(adx.eq.ak0.and.ady.eq.ak0) then
      afk=ak0
      goto 53
      endif

      afk=datan(ady/adx)

      if(adx.lt.ak0.and.ady.ge.ak0) then
      afk=api+afk
      goto 53
      endif
      if(adx.lt.ak0.and.ady.lt.ak0) then
      afk=api+afk
      endif

 53	dsq=dsqrt(adx**2+ady**2)
      atk=datan(dsq/adz)
      if(adz.lt.ak0) then
      atk=api+atk
      endif
      end

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
	function asigma(l,ake,az)
	implicit double precision (a-h)		 
      implicit complex*16 (o-z) 
	xi=(0.d00,1.d00)
	api=dacos(-1.d0)
	ak0=0.d0
	al1=l+1.d0

	ay=az/ake
      sz=al1-xi*ay

	bynn=dImag(uc(sz))
	bxnn=dreal(uc(sz))

	asigma=datan(dabs(bynn/bxnn))
	if(bxnn.lt.ak0.and.bynn.ge.ak0)then
	asigma=api-asigma
	endif

	if(bxnn.le.ak0.and.bynn.lt.ak0)then
	asigma=-(api-asigma)
	endif

	if(bxnn.gt.ak0.and.bynn.lt.ak0)then
	asigma=-asigma
	endif

	return
 	end


ccccccccccccccccccc CL ccccccccccccccccccccccccccccccccccccccccc
 	function cl(l,ake,az)
	implicit double precision (a-h)		 
      implicit complex*16 (o-z) 
	xi=(0.d00,1.d00) 
	api=dacos(-1.d0)

	al1=l+1.d0
	ay=az/ake
      sz=al1-xi*ay

	bxnn=dreal(uc(sz))
	bynn=dImag(uc(sz))
	
	
	amod1=uc(sz)*dconjg(uc(sz))
c	amod=dsqrt((bxnn**2)+(bynn**2))
 	amod=dsqrt(amod1)
	cl=((2.**l)*dexp((api*ay)/2.)*amod)/fac(2*l+1)
     	end
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


C---------------------------------------------------------------------------
ccccccccccccccccccccccccccccccccccccccccccccccccccccc
      function alm(aj1,aj2,aj3,am1,am2,am3)
      implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
      api=dacos(-1.d0)
      ak0=0.d0

      alm1=(2.d0*aj1+1.d0)*(2.d0*aj2+1.d0)*(2.d0*aj3+1.d0)/4.d0/api
      alm1=dsqrt(alm1)
      alm=alm1*a3j(aj1,aj2,aj3,ak0,ak0,ak0)*a3j(aj1,aj2,aj3,am1,am2,am3)

      return
      end

C---------------------------------------------------------
C.                                                  CALCUL DES SYMBOLES 3j         
      function a3j(aj1,aj2,aj3,am1,am2,am3) 
      implicit double precision(a-h,o-z)
      dimension am(9) 
      amm=am1+am2+am3
      if(amm.ne.0.) then
      a3j=0.
      goto 189
      else 
      goto 188
      endif

 188  a=(2*aj3+1) 
      am(1)=(aj1+aj2-aj3) 
      am(2)=(aj1-aj2+aj3) 
      am(3)=(aj2-aj1+aj3) 
      am(4)=aj1+am1 
      am(5)=aj1-am1 
      am(6)=aj2+am2 
      am(7)=aj2-am2 
      am(8)=aj3+am3 
      am(9)=aj3-am3 
      dnm=aj1+aj2+aj3+1 
      afact=1 
      do 1005 i=1,9 
      n=am(i) 
      call at(n,fact,if) 
      afact=afact*fact 
 1005  continue 
      n=dnm 
      call at(n,fact,IF) 
      ay=fact 
      ax=dsqrt(a*afact/ay) 
      asum=0.0 
      do 1006 kk=1,20 
      k=kk-1 
      am(1)=k 
      am(2)=aj1+aj2-aj3-k 
      am(3)=aj1-am1-k 
      am(4)=aj2+am2-k 
      am(5)=aj3-aj2+am1+k 
      am(6)=aj3-aj1-am2+k 
      afact=1 
      do 1007 I=1,6 
      n=am(I) 
      If(n) 1006,1008,1008 
 1008 call at(n,fact,if) 
      afact=afact*fact 
 1007 continue 
      ay=afact 
      asum=asum+(-1)**k/ay 
 1006 continue 
      clebsh=ax*asum 
      a3j=clebsh*((-1)**(aj1-aj2+am3))/dsqrt(2.d0*aj3+1.d0)
 189  return 
      end 
      
      subroutine at(n,fact,if) 
      implicit double precision(a-h,o-z)
      if=0 
      if(n) 1001,1002,1003 
 1001 if=1 
      return 
 1002 fact=1 
      return 
 1003 fact=1 
      do 1004 i=1,n 
      fact=fact*i 
 1004 continue 
      return 
      end
C------------------------------------------------
c calcul des fonctions de Bessel spheriques (salim)
c******************************************
      function asphb(n,bz)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      asphb0 = dsin(bz)/bz
      asphb1 = dsin(bz)/(bz**2.d0)-dcos(bz)/bz
      asphb2 = dsin(bz)*(3.d0/(bz**3.d0)-1.d0/bz)
     $-3.d0*dcos(bz)/(bz**2.d0)

      nif=n-1
      if(nif)10,11,12
 10   asphb = asphb0
      return
 11   asphb = asphb1
      return
 12   if(n.eq.2)then
      asphb = asphb2
      return
      else
      do 20 i=3,n
      asphbr =(2.d0*i-1.d0)*asphb2/bz - asphb1
      asphb1 = asphb2
      asphb2 = asphbr
 20   continue
      asphb = asphbr
      return
      endif
      return
      end
c FIN Bessel

      function asph(n,bz)
c fonction spherique bessel pour bz PETIT
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      dimension av(101)
      api=3.141592654d00
      xi=(0.0d00,1.00d00)
      azf=0.d00
      av0=1.d00/(uc(n+1.5+0.*xi))
      av(1)=(-.25d00*bz*bz)/(uc(n+2.5+0.*xi))

       do 9131 i=2,100
       av(i)=(-.25d00*bz*bz)**i/(fac(i)*uc(n+1.5+i+0.*xi))
       azf=azf+av(i-1)
       am=azf/1000000.d00
       au=av(i)

       if (dabs(au).le.dabs(am)) then
       goto 9132
       endif
 9131  continue
 9132  avf=(azf+av0)*(.5d00*api)**.5d00*((.5d00)**(n+.5))
       asph=(bz**n)*avf
      end

      function asphv(n,bz)
c fonction spherique bessel pour bz, COMPLETE fait appel � asphb et asph
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      dimension a0(46)

      api=3.141592654d00
      xi=(0.0d00,1.00d00)

      if(n.eq.0) then
      if(bz.lt.0.01) then
      asphv=asph(0,bz)
      else
      asphv=asphb(0,bz)
      endif
      goto 81
      endif

      a0(1)=0.02
      a0(2)=0.04
      a0(3)=0.06
      a0(4)=0.12
      a0(5)=0.3
      a0(6)=0.5
      a0(7)=0.85
      a0(8)=1.2
      a0(9)=1.6
      a0(10)=1.9
      a0(11)=2.6
      a0(12)=3.4
      a0(13)=3.7
      a0(14)=4.4
      a0(15)=4.7
      a0(16)=5.2
      a0(17)=6.1
      a0(18)=6.9
      a0(19)=7.8
      a0(20)=8.5
      a0(21)=9.2
      a0(22)=9.6
      a0(23)=10.1
      a0(24)=10.8
      a0(25)=12.1
      a0(26)=12.9
      a0(27)=13.8
      a0(28)=14.3
      a0(29)=14.9
      a0(30)=15.9
      a0(31)=16.8
      a0(32)=17.5
      a0(33)=18.3
      a0(34)=18.3
      a0(35)=20.1
      a0(36)=20.1
      a0(37)=20.4
      a0(38)=21.7
      a0(39)=22.9
      a0(40)=23.8
      a0(41)=23.8
      a0(42)=25.9
      if(bz.lt.a0(n)) then
      asphv=asph(n,bz)
      else
      asphv=asphb(n,bz)
      endif
  81  end
c
      SUBROUTINE COULFG ( RHO,ETA,MINL,MAXL,FC,FCP,GC,GCP,ACCUR, IRET )
C
C     Computes regular and irregular Coulomb wavefunctions.
C
C       this subroutine returns the regular and irregular Coulomb
C     wavefunctions and their derivatives for specific values of
C     ETA and RHO and for a range of l's.  The range of l's (orbital
C     angular momentum) need not begin at l = 0 and, in general,
C     it will be less time consuming to request only those l's
C     that are actually desired.  The conventions of Abramowitz
C     and Stegun (Handbook of Mathematical Functions) are used.
C
C       This subroutine is an adaptation of the Manchester subroutine
C     of the same name (but slightly different argument list) that
C     was published in Computer Physics Communications 8, 377 (1974).
C     by Barnett, Feng, Steed and Goldfarb.  The continued fractions
C     introduced in that article are used in the range RHO >
C     RHO(turn) but completely different procedures are used
C     for RHO < RHO(turn).  The new procedures allow results
C     for RHO < RHO(turn) of accuracy comparable to those for
C     RHO > RHO(turn) in comparable time.
C
C       One of the continued fractions is not convergent for very
C     small RHO and thus this routine will find only f and f' for
C     RHO < .005.  In addition the routine becomes rather slow for
C     RHO < .1.  for very large RHO ( >> 1000 ), another continued
C     fraction converges very slowly and the subroutine will fail
C     to converge in the maximum allowed number of iterations for
C     RHO > 9500 with the exception that larger RHO are possible
C     if ETA is near RHO/2.
C
C       aside from the above limitations, the subroutine has a very
C     large range of ETA,  RHO, and l for which it will return
C     reliable values in reasonable times.  it has been tested for
C     -2000 < ETA < 5000,  1e-6 < RHO < 10000;  0 < l < 1000 .
C     the tests consisted of comparasons to existing routines to
C     locate coding errors and of comparasons to quadruple precision
C     results to determine the numerical stability of the algorithms.
C     however, no verification of the correctness of g or g' for
C     ETA < 0 has been made.
C
C
C     arguments (all floating point arguments are double precision) -
C
C     RHO - the value of the radial coordinate at which f, f', g, and
C           g' are desired.  0 < RHO < 9500 is required.  if
C           RHO < .005, only f and f' will be found.
C
C     ETA - the value of the charge parameter to be used.  the routine
C           has been tested for -2000 < ETA < 5000.  ETA = 0 will
C           result in the computation of the spherical bessel
C           functions times RHO.
C
C     minl - the minimum value of l for which the functions are desired.
C     maxl - the maximum value of l.
C
C     FC, FCP, GC, and GCP - these one dimensional arrays will be
C           set to the computed values of f, f', g, and g' respectively.
C           each array must be of length at least maxl+1 and will
C           be set as
C             array(l+1) = function(l)   minl =< l =< maxl .
C           depending on ETA and RHO, the first minl elements of
C           each array may be used for intermediate computations and
C           their values are not predictable upon exit from coulfg.
C
C     ACCUR - the desired accuracy of convergence of the continued
C          fractions and other series.  in general this will be
C          the relative accuracy of the final values except near
C          a zero of one of the functions.  ACCUR should be in
C          the range
C              1e-6 < ACCUR < 1e-15 ,
C          if it is not, one of the above two values will be used.
C
C     IRET - this integer is set to a return code to indicate that
C          coulfg was successful or the reason for failure:
C        0 - all o.k.; all functions found.
C        1 - some o.k., those for higher l's have under/over-flowed
C        2 - RHO < .005; only f, f' were computed.
C        3 - RHO < .005; only f, f' were computed and some of them
C                        underflowed.
C        4 - all will under/over-flow; no results defined.
C        5 - failed to avoid divide by zero in f'/f loop
C        6 - nonconvergence of r
C        7 - nonconvergence of p + iq
C        8 - nonconvergence of maclauren series
C        9 - nonconvergence of the taylor series about RHO = 2*ETA
C     IRET's of 5 to 9 should be reported to steve pieper ( x4523 )
C
C       the following table gives sample execution times on the
C     /75 and /195.  times are for ACCUR = 1d-14 and for
C     minl = maxl = 0.  in general execution time is weakly dependant
C     on ACCUR and minl.  if maxl > minl, the times required for
C     each additional l are approximatley 0.01 millisec on the /195
C     and 0.15 millisec on the /75.  times for ETA < 0 are comparable to
C     to those for !ETA!.  the final column of the table gives
C     the number of bits lost due to round off and truncation
C     errors and indicates the maximum precision possible on a
C     given machine.  the /360 and /370 have 56 bits of precision
C     (16.8 decimal places) and each 3.3 bits lost represents
C     one decimal place lost.
C
C      ETA    RHO     time in milliseconds    bits lost
C                       /195      /75
C
C        0.      .01     .15       1.2            3
C        0.     1.       .13       1.2            3
C        0.   100.      1.0       11.            11
C        0.  1000.      7.6       81.
C        1.      .1     5.4       81.             9
C        1.     1.      1.0       12.5            8
C        1.    10.       .33       3.7            3
C        1.   100.      1.1       11.
C         1.  1000.      8.1       81.
C       10.     1.      1.5       20.             6
C       10.    10.       .8        8.3            6
C      100.    75.      1.9       21.            10
C      100.   100.      2.0       21.            10
C      100.  1000.      7.3       74.            13
C     1000.  5000.     29.       385.            16
C
C
C     may 23, 1976 - revised version by s. pieper.
C     nov 19, 1976 - fix choice of root for RHO << ETA, ETA > 10
C
C
      IMPLICIT REAL*8 (A-H,O-Z)
      LOGICAL FRSTSW
      DIMENSION FC(1),FCP(1),GC(1),GCP(1),
     1   IVERYB(1)
C
C     vrybig is the result of an overflow
C     big is representative of max number, small is its inverse
C     smalln is  log(small)  (must be accurate)
C     precis is about  100*(machine precision)
C     precln is  > -!log(machine precision)!
C     prert3 is like the cuberoot of the machine precision
      DATA PRERT3 / 2.D-5 /,  PRECIS / 1.D-13 /,  PRECLN /32.2 /
      DATA PI / 3.1415926535897932/
     1    ,BIG/1.D+70/,SMALL/1.D-70/
     2    ,SMALLN/-6.90775527898213705D+2/
C
C     coulomb wavefunctions calculated at RHO = RHO by the
C     continued-fraction method of steed   minl,maxl are actual l-values
C     see barnett feng steed and goldfarb computer physics common 1974
C
C
C     here we limit accuracy to reasonable values for the machine
C
      ACC  = ACCUR
      ACC = DMAX1( ACC, PRECIS )
      ACC = DMIN1( ACC, PRERT3 )
C
      LMAX = MAXL
      LMIN = MINL
      LMIN1= LMIN + 1
      XLL1 = LMIN*LMIN1
      ETA2 = ETA*ETA
C
C     determin which region we are in
C
C     for RHO < .45, q of p+iq is poorly determined so we don't use it.
C     except that for large negative ETA the maclauren series also
C     has problems
C
      IF ( RHO .GT. .45D0 )  GO TO 20
      IF ( ETA .GE. 0 )  GO TO 10
      IF ( -ETA*RHO .GT. 7 )  GO TO 20
C
C     for RHO < .005, we only return f and f' since the p+iq recursion
C     is very slowly convergent  ( for very small ETA it is possible
C     to go to smaller RHO ( RHO > 1e+4*ETA )  but we ignor that here.
C
 10   IF ( RHO .GT. .005D0 )  GO TO 60
      IGOTO = 5
      GO TO 70
C
 20   TURN = ETA + SQRT(ETA2 + XLL1)
      IGOTO = 1
      IF ( RHO .GE. TURN-1.D-4 )  GO TO 100
C
C     we are inside the turning point for minl, can we get outside
C     of it by reducing minl. (this is always possible for
C     ETA < 0).
C
      IF ( RHO .LT. ETA+ABS(ETA) )  GO TO 60
C
C     yes, do so - this is the same as  RHO > RHO(turn)  except
C     we generate some extra f(l), g(l) for  l < minl
C
      LMIN = .5*( SQRT(1+4*((RHO-ETA)**2-ETA2)) - 1 )
      LMIN1 = LMIN + 1
      GO TO 80
C
C     must use a different method to suppliment the bad i q
C     value.  always start with lmin = 0 for simplicity.
C
C     note only ETA > 0 gets to here ( except when RHO < .45 )
C
 60   IGOTO = 2
 70   LMIN = 0
      LMIN1 = 1
      IF ( ETA .LT. 10  .OR.  RHO .LE. ETA )  GO TO 80
      IGOTO = 3
C
 80   XLL1 = LMIN*LMIN1
C
C     here we compute  f'/f  for l = maxl
C     we then recurse down to lmin to generate the unnormalized f's
C     this section is used for all RHO.
C
 100  PL   = LMAX + 1
      RHOUSE = RHO
 105  PLSAVE = PL
 110  FRSTSW = .TRUE.
C     continued fraction for  r = fp(maxl)/f(maxl)
      R  = ETA/PL + PL/RHOUSE
      DQ  = (ETA*RHOUSE)*2.0 + 6*PL**2
      DR = 12*PL + 6
      DEL = 0.0
      D   = 0.0
      F   = 1.0
      X   = (PL*PL - PL + (ETA*RHOUSE))*(2.0*PL - 1.0)
      AI = RHOUSE*PL**2
      DI = (2*PL+1)*RHOUSE
C
C     loop and converge on r
C
      DO 139  I = 1, 100000
      H = (AI + RHOUSE*ETA2)*(RHOUSE - AI)
      X   = X + DQ
      D = D*H + X
C
C     if we pass near a zero of the divisor, start over at
C     larger lmax
C
        IF ( ABS(D) .GT. PRERT3*ABS(DR) )  GO TO 130
       PL = PL + 1
       IF ( PL .LT. PLSAVE+10 )  GO TO 110
       IRET = 5
        RETURN
C
 130     D = 1/D
         DQ = DQ + DR
       DR = DR + 12
       AI = AI + DI
       DI = DI + 2*RHOUSE
       DEL =  DEL*(D*X - 1.0)
       IF (FRSTSW) DEL = -RHOUSE*(PL*PL + ETA2)*(PL + 1.0)*D/PL
        FRSTSW = .FALSE.
        R  = R + DEL
      IF(D.LT.0.0) F = -F
      IF ( ABS(DEL) .LT. ABS(R*ACC) )  GO TO 140
 139  CONTINUE
      IRET = 6
      RETURN
C
C     r has converged;  did we increase lmax
C
 140  IF ( PL .EQ. PLSAVE )  GO TO 160
C
C     recurse down on r to lmax
C     here the only part of f that is of interest is the sign
C
      PL = PL-1
 150     D = ETA/PL + PL/RHOUSE
      F = (R+D)*F
      R = D - (1+ETA2/PL**2)/(R+D)
      PL = PL - 1
      IF ( PL .GT. PLSAVE )  GO TO 150
C
C     now have r(lmax, RHO) or if igoto=4, r(lmin, 2*ETA)
C
 160  IF ( IGOTO .EQ. 4 )  GO TO 210
      FC (LMAX+1) = F
      FCP(LMAX+1) = F*R
      IF( LMAX.EQ.LMIN) GO TO 200
C     downward recursion to lmin for f and fp, arrays GC,GCP are storage
      L  = LMAX
      PL = LMAX
      AR = 1/RHO
      DO 189 LP  = LMIN1,LMAX
         GC (L+1) = ETA/PL + PL*AR
       GCP(L+1) = SQRT( (ETA/PL)**2 + 1 )
      FC (L)   = (GC(L+1)*FC(L+1) + FCP(L+1))/GCP(L+1)
        FCP(L)   =  GC(L+1)*FC(L)   - GCP(L+1)*FC(L+1)
      PL = PL - 1
      L  = L - 1
C
C     if we are getting near an overflow, renormalize everything down
C
       IF ( ABS(FC(L+1)) .LT. BIG )  GO TO 189
         DO 179  LL = L, LMAX
       FC(LL+1) = SMALL*FC(LL+1)
       FCP(LL+1) = SMALL*FCP(LL+1)
 179     CONTINUE
 189  CONTINUE
      F  = FC (LMIN1)
      R = FCP(LMIN1)/F
C
C     here we find
C        p + iq  =  (g'+if')/(g+if)
C     this section is used in all cases except when
C        15 < ETA < RHO < 2*ETA
C
 200  IF ( IGOTO .EQ. 3 )  GO TO 500
      IF ( IGOTO .EQ. 5 )  GO TO 400
C
C     now obtain p + i.q for lmin from continued fraction (32)
C     real arithmetic to facilitate conversion to ibm using real*8
 210  P  = 0.0
      Q  = RHOUSE - ETA
      PL = 0.0
      AR = -(ETA2 + XLL1)
      AI =   ETA
      BR = Q + Q
      BI = 2.0
      WI = ETA + ETA
      DR =   BR/(BR*BR + BI*BI)
      DI =  -BI/(BR*BR + BI*BI)
      DP = -(AR*DI + AI*DR)
      DQ =  (AR*DR - AI*DI)
C
C     loop and converge on p + iq
C
 230     P  =  P + DP
      Q  =  Q + DQ
      PL = PL + 2.0
      AR = AR + PL
       AI = AI + WI
      BI = BI + 2.0
      D  = AR*DR - AI*DI + BR
         DI = AI*DR + AR*DI + BI
         T  = 1.0/(D*D + DI*DI)
      DR =  T*D
       DI = -T*DI
      H  = BR*DR - BI*DI - 1.0
        X  = BI*DR + BR*DI
      T  = DP*H  - DQ*X
       DQ = DP*X  + DQ*H
       DP = T
      IF(PL.GT.46000.) GO TO 920
      IF(ABS(DP)+ABS(DQ).GE.(ABS(P)+ABS(Q))*ACC) GO TO 230
      P  = P/RHOUSE
      Q  = Q/RHOUSE
C
C     we now have  r  and  p+iq,  is this enough
C
      IF ( IGOTO .EQ. 2 )  GO TO 400
C
C     solve for fp,g,gp and normalise f  at l=lmin
C
C     since this is for  RHO > RHO(turn), f and g are reasonable
C     numbers
C
      X = (R-P)/Q
      FMAG = SQRT( 1/(Q*(1+X**2)) )
      W = FMAG/ABS(F)
      F = W*F
      G = F*X
      GP = R*G - 1/F
      IF ( IGOTO .EQ. 4 )  GO TO 600
      GO TO 800
C
C     here   RHO < ETA  or  RHO < 2*ETA < 20  or  RHO < .45
C     we use the maclauren series to get  f( l=0, ETA, RHO )
C
C     first compute  RHO*c(l=0, ETA)
C
 400  C = 2*PI*ETA
      IF ( ABS(C) .GT. .5 )  GO TO 410
C
C     use maclaurin expansion of  x / (exp(x)-1)
C
      X = 0
      T = 1
      AR = 1
      BR = C
      AI = 1
      C = 1
 405     AI = AI + 1
      AR = AR*BR/AI
      C = C + AR
      IF ( ABS(AR) .GE. ACC*C )  GO TO 405
      C = 1/C
      GO TO 430
C
C     here ETA is not tiny.
C
 410  IF ( ETA .GT. 0 )  GO TO 420
      C = -C
      X = 0
      T = 1
      GO TO 425
 420  X = -SMALLN - PI*ETA
      T = SMALL
 425  IF ( C .LT. PRECLN )  C = C / (1-EXP(-C))
 430  C = RHO*SQRT(C)
      B1 = 1
      B2 = ETA*RHO
      SUM = B1 + B2
      AI = 6
      DI = 6
      DO 449  I = 1, 10000
        B3 = ( (2*ETA*RHO)*B2 - (RHO**2)*B1 ) / AI
      AI = AI + DI
      DI = DI + 2
       SUM = SUM + B3
      STOP = ABS(B1) + ABS(B2) + ABS(B3)
      B1 = B2
         B2 = B3
         IF ( ABS(SUM) .LT. BIG )  GO TO 445
       X = X - SMALLN
      SUM = SUM*SMALL
         B1 = B1*SMALL
      B2 = B2*SMALL
 445     IF ( STOP .LT. ACC*ABS(SUM) )  GO TO 450
 449  CONTINUE
      IRET = 8
      RETURN
C
 450  SUM = ( C*EXP(X)*SUM ) * T
C
C     did it underflow
C
      IF ( SUM .EQ. 0 )  GO TO 900
C
C     we now have  f (=sum),  r,  and p  ( p only if RHO > .005 )
C     use the wronskian as the 4th condition
C
      W = SUM/F
      F = SUM
      IF ( IGOTO .EQ. 5 )  GO TO 850
      X = (R-P)*F
      IF ( ABS(X) .GT. PRERT3 )  GO TO 480
C
C     here f**3 and f**4 terms are less than machine precision
C
      G = 1/X
      GP = P*G
      GO TO 800
C
C     here we must include f**3, f**4; we must also worry about
C     which sign of the root to use.
C     the positive root applies for g > f; else the negative root
C     we use q in determining which is correct
C
 480  B1 = .5/X
      B2 = B1 * SQRT(1-4*(X*F)**2)
      G = B1 + B2
C     g > f in all of region 2 for ETA > 0
      IF ( ETA .GE. 0 )  GO TO 490
      SUM = 1/Q - F**2
      GP = B1 - B2
      IF ( ABS(G**2-SUM) .GT. ABS(GP**2-SUM) )  G = GP
 490  GP = P*G - X*F/G
      GO TO 800
C
C     ETA > 15  and  ETA < RHO < 2*ETA
C
C     we find g and g' for lmin, RHO=2*ETA using the above method
C     consisting of r, p+iq, and w.
C
 500  RHOUSE = ETA+ETA
      PL = LMIN+1
      IGOTO = 4
      GO TO 105
C
C     now we have  g, g'  at the turning point, go in using taylor
C
C
 600  DEL = RHOUSE - RHO
      B1 = G
      B2  = -DEL*GP
      B3 = 0
      G = B1+B2
      ACCR = ACC/2
      DELINV = -1/DEL
      DFACTR = 3*DELINV
      X = DEL/RHOUSE
      AI = X+X
      DI = AI+AI
      AR = 6
      DR = 6
      DO 639  I = 1, 10000
      S = ( AI*B3 + (X*DEL**2)*B1 ) / AR
      AR = AR + DR
      DR = DR + 2
       AI = AI + DI
      DI = DI + 2*X
      G = G + S
       GP = GP + DFACTR*S
       IF ( G .GE. VRYBIG )  GO TO 900
         DFACTR = DFACTR + DELINV
        B1 = B2
         B2 = B3
         B3 = S
      IF ( S .LT. ACCR*G )  GO TO 650
 639  CONTINUE
      IRET = 9
      RETURN
C
C     here we have  r = f'/f,  g,  g'
C     use wronskian as the 4th condition
C
 650  F = FC(LMIN1)
      R = FCP(LMIN1)/F
      SUM = 1/(R*G-GP)
      W = SUM/F
      F = SUM
C
C     we now have  f, r = f'/f, g, g'  at lmin
C
C     upward recursion from GC(lmin) and GCP(lmin),stored values are RHO
C     renormalise FC,FCP for each l-value
C
 800  GC (LMIN1) = G
      GCP(LMIN1) = GP
      FC(LMIN1) = F
      FCP(LMIN1) = R*F
      IRET = 0
      IF(LMAX.EQ.LMIN)  RETURN
      DO  829  L = LMIN1,LMAX
      T        = GC(L+1)
      GC (L+1) = (GC(L)*GC (L+1) - GCP(L))/GCP(L+1)
      GCP(L+1) =  GC(L)*GCP(L+1) - GC(L+1)*T
      FC (L+1) = W*FC (L+1)
 829     FCP(L+1) = W*FCP(L+1)
 840  IF ( ABS(FC(LMAX+1))+ABS(FCP(LMAX+1)) .EQ. 0 )  IRET = IRET+1
      RETURN
C
C     RHO < .005;  we cannot find p or q and so return only f, f'.
C
 850  FC(LMIN1) = F
      FCP(LMIN1) = R*F
      IRET = 2
      IF ( LMAX .EQ. LMIN )  RETURN
      DO 859  L = LMIN1, LMAX
      FC(L+1) = W*FC(L+1)
      FCP(L+1) = W*FCP(L+1)
 859  CONTINUE
      GO TO 840
C
C     f and g are out of the machine exponent range for lmin.
C     it will be even worse for  l > lmin  so give up and return
C
 900  IRET = 4
      RETURN
C
C     p + iq failed to converge
 920  IRET = 7
      RETURN
C
      END

c -----------------------------
c    function tcn1(alpha,az,adx,ady,adz,akx,aky,akz,n,l,am)
	function tcn1(alpha,adx,ady,adz,akx,aky,akz,n,l,am)
	implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
	dimension aw(500),dx(500)
	nleg=100
      call GAULEG(-1.d0,1.d0,dx,aw,nleg,2d-16)            
c      open(unit=3,file='SDCS.dat',status='unknown')

      api=dacos(-1.d0)
	xi=(0.d0,1.d0)
	xii=(0.d0,-1.d0)

	ari=0.d0
	arf=30.d0

	eti=0.d0
	etf=api

	hii=0.d0
	hif=2*api

	qs=(0.d0,0.d0)
	do i=1,nleg
	do j=1,nleg
	do k=1,nleg

	ar=(arf/2.d0)*(dx(i)+1.d0)
	et=(etf/2.d0)*(dx(j)+1.d0)
	hi=(hif/2.d0)*(dx(k)+1.d0)

	arx=ar*dcos(hi)*dsin(et)
	ary=ar*dsin(hi)*dsin(et)
	arz=ar*dcos(et)
	ar1=dsqrt(arx**2.d0+ary**2.d0+arz**2.d0)
c	print*,ar1

	ak=dsqrt(akx*akx+aky*aky+akz*akz)

	akr=akx*arx+aky*ary+akz*arz
	adr=adx*arx+ady*ary+adz*arz
	amkr=ak*ar


	qN1=1.d0/(dsqrt((2*api))**3)
c	b1=az/ak
	b2=azz(ar)/ak  ! charge
c	tz1=1.d0-xi*b1
	tz2=1.d0-xi*b2
c	ze1=xi*b1
	ze2=xi*b2
	zz=(1.d0,0.d0)
	zi=xi*(akr+amkr)


c	phic1=qN1*cdexp(-xi*akr)*dexp(api*b1/2.d0)*uc(tz1)*uf1(ze1,zz,zi)
	phic2=qN1*cdexp(-xi*akr)*dexp(api*b2/2.d0)*uc(tz2)*uf1(ze2,zz,zi)
c	phic=phic2-phic1
c	ay00=1.d0/dsqrt(4.d0*api)
	his=(ar**(n-1))*dexp(-alpha*ar)
	ax=dcos(et)
	ay=hi
	qylm= ylm(l,am,ax,ay)

c	tf=phic1*his*cdexp(xi*adr)*qylm
	tf=phic2*his*cdexp(xi*adr)*qylm

	qs=qs+aw(i)*aw(j)*aw(k)*dsin(et)*ar*ar*(arf/2.d0)
     $*(etf/2.d0)*(hif/2.d0)*tf	 
	enddo
	enddo
	enddo
	tcn1=qs
	end

	!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	function azz(ar0)
	implicit doubleprecision (a-h)
	implicit complex*16 (o-z)
	a=27.d0/16.d0
	azz=1.d0+(1.d0+a*ar0)*dexp(-2.d0*a*ar0)
	end

	!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
c	function G(n,b,ar0)
c	implicit doubleprecision (a-h)
c	implicit complex*16 (o-z)
c	as1=0.d0
c	do k=1,n+1
c	i=k-1
c	as1=as1+(fac(n)/fac(i))*(b*ar0)**i
c	end do
c	G=(dexp(-b*ar0)/(b**(n+1)))*as1
c	end

	!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
	function az(ar0)
	implicit doubleprecision (a-h)
	implicit complex*16 (o-z)
	a=27.d0/16.d0
	aN=2.d0*dsqrt(a**3)
	d=(2.d0*a)**3
	de=2.d0/d
	az=2.d0-(an*an)*(de-G(2,2.d0*a,ar0)+ar0*G(1,2.d0*a,ar0))
	end
	!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      function ylm(l,am,ax,ay)
c fonction y(l,m) harmoniques sph�riques 
c ax=cos (theta) 
c ay=phi      
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      api=3.141592654d00 
      xi=(0.0d00,1.00d00) 
      m=nint(am)
c     write (*,*) m,am
c     stop
      if(l.eq.0) then
      if(m.ne.0) then
      ylm=0.d00
      else
c     write (*,*) m,am
      ylm=1./dsqrt(4.*api)
c     write(*,*)  1./dsqrt(4.*api)
      endif
      endif
      if(am.ge.0) then
      ap=dsqrt(fac(l-m)/fac(l+m))
      an=((-1.)**m)*dsqrt((2.*l+1)/(4.*api))
      ylm=ap*an*cdexp(xi*m*ay)*algndr(l,m,ax)
      else
      m=-m
      ap=dsqrt(fac(l-m)/fac(l+m))
      an=dsqrt(((2.*l+1)/(4.*api)))
      ylm=ap*an*cdexp(-xi*m*ay)*algndr(l,m,ax)
      endif 
      end
      function algndr(l,m,ax)
c fonction polynomes de legendre associ�s aux harmoniques sph�riques  
c ax=cos (theta)     
      implicit double precision (a-h)
      bx=dabs(ax)
      a1=1.d00
c      if(m.lt.0.or.m.gt.l.or.bx.gt.a1) then
c      write(6,*) 'PB sur le polynome de legendre l,m,ax'
c      endif
      amm=1.d00
      if(m.gt.0) then 
      asomx2=dsqrt((1.d00-ax)*(1.d00+ax))
      fact=1.d00
      do 11 i=1,m
      amm=amm*fact*asomx2
      fact=fact+2.d00
  11  continue
      endif
      if(l.eq.m) then
      algndr=amm
      else
      ammp1=ax*(2*m+1)*amm
      if(l.eq.m+1) then
      algndr=ammp1
      else
      do 12 ll=m+2,l
      all=(ax*(2*ll-1)*ammp1-(ll+m-1)*amm)/(ll-m)
      amm=ammp1
      ammp1=all
  12  continue
      algndr=all
      endif
      endif
      return
      end



	function tf(ak,alph)
	implicit doubleprecision (a-h)
	implicit complex*16 (o-z)
	api=dacos(-1.d0)
	aff=(ak*ak+alph*alph)
	afun=aff**3
	appi=dsqrt((2.d0*api)**3)*3.d0
	ac=(2*dsqrt(alph**3))/(appi)
	xi=(0.d0,1.d0)
	tf=(ac*32.d0*api*xi*ak*alph)/afun
	return
	end

c	function tv(ak,alph)
c	implicit doubleprecision (a-h)
c	implicit complex*16 (o-z)
c	api=dacos(-1.d0)
c	appi=dsqrt((2.d0*api)**3)*3.d0
c	anom=4.d0*dsqrt(api)*(alph**2.5d0)*(alph-ak)*(alph-ak)*2*api
c	aden=appi*ak*(alph**2+ak**2)*(alph**2+ak**2)
c	tv=anom/aden
c	return
c	end





	function q1p(a,az,adx,ady,adz,akx,aky,akz,c)
      implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
c	  NON slater
      api=3.141592654d00
      xi=(0.0d00,1.0d00)
      

      al1=akx*akx+aky*aky+akz*akz
      ak1=dsqrt(al1)
      aq=adx*adx+ady*ady+adz*adz
      al3=aq+al1-2.*(adx*akx+ady*aky+adz*akz)
      qz=az*xi/ak1
      sz=1.-qz

      qz5=2.*xi*ak1
      r=a
      x=r-xi*ak1
      qa=al3+r*r
      qab=aq+r*r-al1-2.*xi*r*ak1
      qb=qab-qa
      ucd=uc(sz)*cdexp(api*qz/(2.*xi))
      
      aqkz=adz-akz
      q01x=akx+xi*aky
      qk1x=-adx-xi*ady+akx+xi*aky
      q01y=-akx+xi*aky
      qk1y=adx-xi*ady-akx+xi*aky
      akp2=aq-al3-al1

     
      if(c.eq.0.) then
      app=6.**.5/api
      va2=aqkz
      vb2=akz
      goto 272   
      endif  
      if(c.eq.1.) then 
      app=3.**.5/api
      va2=qk1x
      vb2=-q01x
      goto 272   
      endif  
      if(c.eq.(-1.)) then 
      app=3.**.5/api
      va2=qk1y
      vb2=-q01y
      goto 272   
      endif  

c 2p
 272  up1=q0(qa,qz-2.)*q0(qab,-qz-1.)
      up2=tp0(qa,qb,qz,va2,vb2)
      us=(up1*up2)*xi*app*ucd

      q1p=us
      end


	






 
      function uf1(za,zc,z)
c fonction 1f1 incomplete pour z inf a 1  , compl�t�e par usr
c handbook p.504
       implicit double precision (a-h)
       implicit complex*16 (o-z)
       dimension u(291)
       z1=1.
       i00=0
       ic=int(zc)
       ia=int(za)
       ica=ic-ia
       aua=dreal(za)
       bua=dimag(za)
       bva=dabs(bua)
       ina=nint(aua)
       au4=dabs(aua-ina)
       aee=.0001 
cas divergence zc entier et za entier et c-a sup 0
       if (zc.eq.ic.and.ic.le.i00.and.za.eq.ia.and.ica.gt.i00)then
       write(*,*) "impossible,c=-m et a ou b neq -n"
       stop
       endif



cas divergence zc entier negatif ou nul 
       if (zc.eq.ic.and.ic.le.i00) then
       write(*,*) "impossible,c=-m et a ou b neq -n"
       stop
       endif


       if (zc.eq.za) then
       uf1=cdexp(z)
       goto 9133
       endif
cas z grand (sup.20)  
       anorm=cdabs(z)
       acut=22.
       if (anorm.gt.acut) then
       uf1=usr(za,zc,z)
       goto 9133
       endif 

       zs=0. 
       u(1)=za*z/zc
       do 9131 i=1,290
       u(i+1)=u(i)*(za+i)*z/((zc+i)*(i+1.))
       zs=zs+u(i)
       am=dreal(zs/100000.)
       au=dreal(u(i+1))
       bm=dimag(zs/100000.)
       bu=dimag(u(i+1))
       if (dabs(au).le.dabs(am).and.dabs(bu).le.dabs(bm)) then
       goto 9132
       endif
 9131  continue
 9132  uf1=zs+1.
        if (i.ge.90) then
       write(*,*)"attention 90 points utilises pour serie uf1",i 
       endif
 9133  end

      function usr(za,zc,z)
c fonction 1f1 incomplete pour z grand
c handbook p.508 13.5.1
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      dimension u(101),v(101)


      xi=(0.0d00,1.0d00)
      api=3.141592654d00
      api2=api*.5
      api2m=-api*.5
      api32=3.*api2
      api32m=-api32
      au0=0.
      arz=dreal(z)
      aiz=dimag(z)
      if (aiz.gt.au0.and.arz.eq.au0) then
      atat=api/2.
      goto 9520
      endif
      if (aiz.lt.au0.and.arz.eq.au0) then
      atat=-api/2.
      goto 9520
      endif

      atat=datan(aiz/arz)
      
 9520 zrr=0.


      zss=0.
      u(1)=za*(1.+za-zc)/(-z)
      v(1)=(zc-za)*(1.-za)/(z)

      do 9521 i=1,100
      u(i+1)=u(i)*(za+i)*(1.+za-zc+i)/((i+1.)*(-z))
      zrr=zrr+u(i)
      arm=dreal(zrr/10000.)
      aru=dreal(u(i+1))
      brm=dimag(zrr/10000.)
      bru=dimag(u(i+1))
      if (dabs(aru).le.dabs(arm).and.dabs(bru).le.dabs(brm)) then
      goto 9522
      endif
 9521 continue
 9522 usr1=1.+zrr

      if (i.ge.90) then
      write (*,*) "attention 90 pts pour serie usr1",i 
      endif

      do 9531 j=1,100
      v(j+1)=v(j)*(zc-za+j)*(1.-za+j)/((j+1.)*z)
      zss=zss+v(j)
      asm=dreal(zss/10000.)
      asu=dreal(v(j+1))
      bsm=dimag(zss/10000.)
      bsu=dimag(v(j+1))
      if (dabs(asu).le.dabs(asm).and.dabs(bsu).le.dabs(bsm)) then
      goto 9532
      endif
 9531 continue
 9532 usr2=1.+zss



      if (j.ge.90) then
      write (*,*) "attention 90 pts pour serie usr2",j 
      endif

      if (atat.gt.api2m.and.atat.le.api32) then
      usr3=usr1*(cdexp(xi*api*za))*z**(-za)*uc(zc)/(uc(zc-za))
      goto 9533
      endif
      if (atat.gt.api32m.and.atat.le.api2m) then
      usr3=usr1*(cdexp(-xi*api*za))*z**(-za)*uc(zc)/(uc(zc-za))
      goto 9533
      endif
      if (atat.eq.api32m.or.atat.eq.api32) then
      write (*,*) "attention arctang non defini pour usr"
      endif
 9533 usr6=usr2*uc(zc)*(cdexp(z))*z**(za-zc)/(uc(za))
      usr=usr3+usr6
      end



c fonction factorielle
      function fac(n)
      implicit double precision (a-i)
      implicit complex*16 (o-z)
      fac=1.
      do 700 i=2,n
      fac=fac*i
 700  continue
      end

c fonction de normation des slater
      function fa(a,l1)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      fa=(a+a)**(1.5+l1)/dsqrt(fac(2+l1+l1))
      end

      function ulog(z)
c fonction log avec complexes
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      xi=(0.0d00,1.00d00)
      api=3.141592654d00
      bx=dreal(z)
      by=dimag(z)
      cn=cdabs(z)
      au0=0.
      if(bx.eq.au0) then
       if(by.lt.au0) then
        ulog=-0.5*xi*api+dlog(cn)
        goto 9301
        else 
        ulog=0.5*xi*api+dlog(cn)
        goto 9301
        endif
        else 
      atet=datan(by/bx)
      if(bx.lt.au0.and.by.ge.au0) then
      atet=api+atet
      goto 9300
      endif
      if(bx.lt.au0.and.by.lt.au0) then
      atet=-(api-atet)
      endif
 9300 ulog=dlog(cn)+xi*atet
 9301 endif
      end

     
	function uga(sz)
cfonction gamma incomplete pour reel de z positif
c handbook p.256 6.1.34  
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      dimension a(19)
      api=3.141592654d00 
      au=2.0
      a(1)=1.0
      a(2)=.5772156649
      a(3)=-.6558780715
      a(4)=-.042002635
      a(5)=.1665386113
      a(6)=-.0421977345
      a(7)=-.0096219715
      a(8)=.0072189432
      a(9)=-.0011651675
      a(10)=-.0002152416
      a(11)=.0001280502
      a(12)=-.0000201348
      a(13)=-.0000012504
      a(14)=.0000011330
      a(15)=-.0000002056
      a(16)=.0000000061
      a(17)=.000000005
      a(18)=-.0000000011
      a(19)=.0000000001
      ann=cdabs(sz)
      if (ann.le.au) then
      us=0.
      do 9010 i=1,19
      ui=i+.0
      sn=a(i)*(sz**ui)
      us=us+sn
 9010 continue
      uga=1./us
      else
      uga=stir(sz)
      endif
      end

      function stir(sz)
c fonction gamma stirling handbook p.257 6.1.37
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      api=3.141592654d00 
      s2=1./(12.*sz)
      s3=1./(288.*sz*sz)
      s4=-139./(51840.*sz*sz*sz)
      s5=-571./(2488320.*sz*sz*sz*sz)
      ss=(1.+s2+s3+s4+s5)*dsqrt(2.*api)
      stir=ss*cdexp((sz-.5)*ulog(sz))*cdexp(-sz)
      end

      function uc(sz)
c fonction gamma complete handbook p.256 6.1.17
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      api=3.141592654d00
      au=dreal(sz)
      bu=dimag(sz)
      inz=nint(au)
      au8=dabs(au-inz)
      bv=dabs(bu)
      ae8=0.0000001
      i00=0
      au0=0.
      if (bv.lt.ae8.and.au8.lt.ae8.and.inz.le.i00) then
      write(*,*)"impossible pour gamma entier negatif ou nul"
      stop
      endif
      if(au.eq.au0.and.bu.lt.au0) then
      bum=-bu
      ug1=2.*(api/bum)/(dexp(api*bum)-dexp(-api*bum))
      sz2=-sz      
      uc=ug1/uga(sz2)
      go to 9900
      endif

      if(au.lt.au0) then
      ugg=api/(cdsin(api*sz))
      sz1=1.-sz
      uc=ugg/uga(sz1)
      else
      uc=uga(sz)
      endif
 9900 end


      
      function qcj(x)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      qcj=x*dconjg(x)
      end

c fonctions annexes pour calculer les transformees fouriercoulomb
      function q0(x,y)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q0=x**y
      end
      function q1(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q1=2.*z*y*(x**(y-1.))
      end
      function q2(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q2=2.*y*(x**(y-2.))*(x+2.*z*z*(y-1.))
      end
      function q3(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q3=z*y*(y-1.)*x**(y-3.)*(8.*z*z*(y-2.)+12.*x)
      end
      function q4(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q4=3.*x*x+12.*z*z*(y-2.)*x+4.*z**4.*(y-2.)*(y-3.)
      q4=q4*4.*y*(y-1.)*x**(y-4.)
      end
      function q5(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q5=15.*x*x+20.*z*z*(y-3.)*x+4.*z**4.*(y-3.)*(y-4.)
      q5=q5*8.*z*y*(y-1.)*(y-2.)*x**(y-5.)
      end
      function q6(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q6=15.*x*x*x+90.*z*z*x*x*(y-3.)+60.*x*z**4.*(y-3.)*(y-4.)
      q6=q6+8.*z**6.*(y-3.)*(y-4.)*(y-5.)
      q6=q6*8.*y*(y-1.)*(y-2.)*x**(y-6.)
      end
      function q7(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q7=105.*x*x*x+210.*z*z*(y-4.)*x*x+84.*z**4.*(y-4.)*(y-5.)*x
      q7=q7+8.*z**6.*(y-4.)*(y-5.)*(y-6.)
      q7=q7*16.*y*(y-1.)*(y-2.)*(y-3.)*z*x**(y-7.)
      end
      function q8(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q8=105.*(x**4.+8.*z*z*(y-4.)*x*x*x+8.*z**4.*(y-4.)*(y-5.)*x*x)
      q8=q8+224.*z**6.*(y-4)*(y-5.)*(y-6.)*x
      q8=q8+16.*z**8.*(y-4.)*(y-5.)*(y-6.)*(y-7.)
      q8=q8*16.*y*(y-1.)*(y-2.)*(y-3.)*x**(y-8.)
      end
      function q9(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q9=x*x*(945.*x*x+2520.*z*z*(y-5.)*x+1512.*z**4.*(y-5.)*(y-6.))
      q9=q9+288.*z**6.*(y-5.)*(y-6.)*(y-7.)*x
      q9=q9+16.*z**8.*(y-5.)*(y-6.)*(y-7.)*(y-8.)
      q9=q9*32.*y*(y-1.)*(y-2.)*(y-3.)*(y-4.)*z*x**(y-9.)
      end
      function q10(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      q10=945.*x**5.+9450.*z*z*(y-5.)*x**4.
      q10=q10+12600.*z**4.*(y-5.)*(y-6.)*x**3.
      q10=q10+5040.*z**6.*(y-5.)*(y-6.)*(y-7.)*x*x
      q10=q10+720.*z**8.*(y-5.)*(y-6.)*(y-7.)*(y-8.)*x
      q10=q10+32.*z**10.*(y-5.)*(y-6.)*(y-7.)*(y-8.)*(y-9.)
      q10=q10*32.*y*(y-1.)*(y-2.)*(y-3.)*(y-4.)*x**(y-10.)
      end
      function q11(x,y,z) 
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      u11=10395.*x**5.+34650.*z*z*(y-6.)*x**4.
      u12=27720.*z**4.*(y-6.)*(y-7.)*x**3.
      u13=7920.*z**6.*(y-6.)*(y-7.)*(y-8.)*x*x
      u14=880.*z**8.*(y-6.)*(y-7.)*(y-8.)*(y-9.)*x
      u15=32.*z**10.*(y-6.)*(y-7.)*(y-8.)*(y-9.)*(y-10.)
      q11=(u11+u12+u13+u14+u15)*64.*z*y*(y-1.)*(y-2.)
     1     *(y-3.)*(y-4.)*(y-5.)*x**(y-11.)
      end
      function q12(x,y,z)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      u11=10395.*x**6.+124740.*z*z*(y-6.)*x**5.
      u12=207900.*z**4.*(y-6.)*(y-7.)*x**4.
      u13=110880.*z**6.*(y-6.)*(y-7.)*(y-8.)*x**3.
      u14=23760.*z**8.*(y-6.)*(y-7.)*(y-8.)*(y-9.)*x*x
      u15=2112.*z**10.*(y-6.)*(y-7.)*(y-8.)*(y-9.)*(y-10.)*x
      u16=64.*z**12.*(y-6.)*(y-7.)*(y-8.)*(y-9.)*(y-10.)*(y-11.)
      q12=(u11+u12+u13+u14+u15+u16)*64.*y*(y-1.)*(y-2.)
     1     *(y-3.)*(y-4.)*(y-5.)*x**(y-12.)
      end

      function tp0(x,y,z1,z2,z3)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tp0=(x+y*(1.-z1))*z2+x*z1*z3
      end
      function tp1(z1,z2,z3,z4,z5)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tp1=(2.*z4-z5*(1.-z1))*z2+2.*z4*z1*z3
      end
      function tp2(z1,z2,z3)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tp2=2.*(z2+z1*z3)
      end

      function td0(x,y,z1,z2,z3)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      td0=x*x*z1-x*y*z2+y*y*z3
      end
      function td1(x,y,z1,z2,z3,z4,z5)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      td1=4.*x*z1*z4-2.*y*z2*z4+x*z2*z5-2.*y*z3*z5
      end
      function td2(x,y,z1,z2,z3,z4,z5)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      td2=2.*(z1*(2.*x+4.*z4*z4)+z2*(2.*z4*z5-y)+z5*z5*z3)
      end
      function td3(z1,z2,z4,z5)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      td3=6.*(4.*z4*z1+z5*z2)
      end
      function td4(z1)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      td4=24.*z1
      end

      function tf0(x,y,z1,z2,z3,z4)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tf0=x*x*x*z1-x*x*y*z2+x*y*y*z3-y*y*y*z4
      end
      function tf1(x,y,z1,z2,z3,z4,z5,z6)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tf1=6.*x*x*z1*z5-z2*(4.*x*y*z5-z6*x*x)+z3*2.*(y*y*z5-y*x*z6)
      tf1=tf1+z4*3.*y*y*z6
      end
      function tf2(x,y,z1,z2,z3,z4,z5,z6)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tf2=6.*z1*(x*x+4.*x*z5*z5)-z2*4.*(2.*z5*z5*y+x*y-2.*z5*z6*x)
      tf2=tf2+2.*z3*(y*y-4.*z5*z6*y+z6*z6*x)-6.*z4*y*z6*z6
      end
      function tf3(x,y,z1,z2,z3,z4,z5,z6)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tf3=24.*z1*z5*(3.*x+2.*z5*z5)-12.*z2*(2.*y*z5-2.*z5*z5*z6-z6*x)
      tf3=tf3+12.*z3*z6*(-y+z6*z5)+6.*z4*z6*z6*z6
      end
      function tf4(x,y,z1,z2,z3,z5,z6)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tf4=72.*z1*(x+4.*z5*z5)-24.*z2*(y-4.*z5*z6)
      tf4=tf4+24.*z3*z6*z6
      end
      function tf5(z1,z2,z5,z6)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tf5=720.*z5*z1+120.*z6*z2
      end
      function tf6(z1)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tf6=720.*z1
      end


      function tg0(x,y,z1,z2,z3,z4,z5)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg0=x*x*x*x*z1-x*x*x*y*z2+x*x*y*y*z3-x*y*y*y*z4+y*y*y*y*z5
      end
      function tg1(x,y,z1,z2,z3,z4,z5,z6,z7)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg1=8.*x*x*x*z1*z6-z2*x*x*(6.*z6*y-z7*x)
      tg1=tg1+z3*2.*x*y*(2.*z6*y-z7*x)
      tg1=tg1-z4*y*y*(2.*z6*y-3.*z7*x)-4.*z7*y*y*y*z5
      end
      function tg2(x,y,z1,z2,z3,z4,z5,z6,z7)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg2=8.*z1*x*x*(x+6.*z6*z6)-6.*x*z2*(x*y+4.*z6*z6*y-2.*z7*z6*x)
      tg2=tg2+2.*z3*(2.*x*y*y+4.*z6*z6*y*y-8.*z7*z6*x*y+z7*z7*x*x)
      tg2=tg2-2.*z4*y*(y*y-6.*z7*z6*y+3.*z7*z7*x)+12.*z7*z7*y*y*z5
      end
      function tg3(x,y,z1,z2,z3,z4,z5,z6,z7)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg30=48.*z1*x*z6*(3.*x+4.*z6*z6)
      tg31=-6.*z2*(12.*x*y*z6-3.*x*x*z7+8.*z6**3.*y-12.*z7*z6*z6*x)
      tg32=24.*z3*(z6*y*y-z7*x*y-2.*z7*z6*z6*y+z7*z7*z6*x)
      tg33=-6.*z4*z7*(-3.*y*y+6.*z7*z6*y-z7*z7*x)
      tg3=tg30+tg31+tg32+tg33-24.*z7**3.*y*z5
      end
      function tg4(x,y,z1,z2,z3,z4,z5,z6,z7)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg40=z1*(144.*x*x+1152.*x*z6*z6+384.*z6**4.)
      tg41=-z2*(72.*x*y+288.*z6*z6*y-288.*z7*z6*x-192.*z7*z6*z6*z6)
      tg42=z3*(24.*y*y-192.*z7*z6*y+48.*z7*z7*x+96.*z7*z7*z6*z6)
      tg43=-z4*(72.*z7*z7*y-48.*z6*z7*z7*z7)
      tg4=tg40+tg41+tg42+tg43+24.*z7**4.*z5
      end
      function tg5(x,y,z1,z2,z3,z4,z6,z7)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg50=z1*(2880.*x*z6+3840.*z6**3.)
      tg51=-z2*(720.*y*z6-360.*z7*x-1440.*z6*z6*z7)
      tg52=z3*(-240.*y*z7+480.*z6*z7*z7)
      tg53=z4*120.*z7**3.
      tg5=tg50+tg51+tg52+tg53
      end
      function tg6(x,y,z1,z2,z3,z6,z7)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg60=z1*(2880.*x+17280.*z6*z6)
      tg61=-z2*(720.*y-4320.*z7*z6)
      tg62=z3*720.*z7*z7
      tg6=tg60+tg61+tg62
      end
      function tg7(z1,z2,z6,z7)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg70=z1*40320.*z6
      tg71=z2*5040.*z7
      tg7=tg70+tg71
      end
      function tg8(z1)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tg8=z1*40320.
      end
  
      function th0(x,y,z1,z2,z3,z4,z5,z6)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      th0=x*x*x*x*x*z1-x*x*x*x*y*z2+x*x*x*y*y*z3-x*x*y*y*y*z4
     1 +x*y*y*y*y*z5-y*y*y*y*y*z6
      end
      function th1(x,y,z1,z2,z3,z4,z5,z6,z7,z8)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      th1=10.*x*x*x*x*z1*z7-z2*x*x*x*(8.*z7*y-z8*x)
      th1=th1+z3*x*x*y*(6.*z7*y-2.*z8*x)-z4*x*y*y*(4.*z7*y-3.*z8*x)
     1 +z5*y*y*y*(2.*z7*y-4.*z8*x)+5.*z6*z8*y*y*y*y
      end
      function th2(x,y,z1,z2,z3,z4,z5,z6,z7,z8)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      th2=x*x*x*z1*(10.*x+80.*z7*z7)
     1  -z2*x*x*(8.*x*y+48.*z7*z7*y-16.*z7*z8*x)
      th2=th2+z3*x*(6.*x*y*y+24.*z7*z7*y*y-24.*z7*z8*x*y+2.*z8*z8*x*x)
     1 -z4*y*(4.*x*y*y+8.*z7*z7*y*y-24.*z7*z8*x*y+6.*z8*z8*x*x)
     1 +z5*y*y*(2.*y*y-16.*z7*z8*y+12.*z8*z8*x)-z6*20.*z8*z8*y*y*y
      end
      function th3(x,y,z1,z2,z3,z4,z5,z6,z7,z8)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      th3=240.*x*x*z1*z7*(x+2.*z7*z7)
     1  -z2*x*(144.*z7*x*y-24.*z8*x*x+192.*z7*z7*z7*y-144.*z8*z7*z7*x)
     1 +z3*(72.*z7*x*y*y-36.*z8*x*x*y+48.*z7*z7*z7*y*y
     1              -144.*z8*z7*z7*x*y+36.*z7*z8*z8*x*x)
     1 -z4*(24.*z7*y*y*y-36.*z8*x*y*y-72.*z7*z7*z8*y*y
     1               +72.*z8*z8*z7*x*y-6.*z8*z8*z8*x*x)
     1 +z5*y*(-24.*z8*y*y+72.*z7*z8*z8*y-24.*z8*z8*z8*x)
     1  +z6*60.*z8*z8*z8*y*y
      end
      function th4(x,y,z1,z2,z3,z4,z5,z6,z7,z8)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      th4=240.*x*z1*(x*x+12.*z7*z7*x+8.*z7*z7*z7*z7)
     1  -z2*(144.*x*x*y+1152.*x*y*z7*z7-576.*z7*z8*x*x
     1          -768.*z8*z7*z7*z7*x+384.*z7*z7*z7*z7*y)
     1 +z3*(72.*x*y*y+288.*z7*z7*y*y-576.*z7*z8*x*y+72.*z8*z8*x*x
     1            -384.*z8*z7*z7*z7*y+288.*z8*z8*z7*z7*x)
     1 -z4*(24.*y*y*y-288.*z7*z8*y*y+144.*z8*z8*x*y+288.*z7*z7*z8*z8*y
     1               -96.*z8*z8*z8*z7*x)
     1 +z5*(144.*z8*z8*y*y-192.*z7*z8*z8*z8*y+24.*z8*z8*z8*z8*x)
     1  -z6*120.*z8*z8*z8*z8*y
      end
      function th5(x,y,z1,z2,z3,z4,z5,z6,z7,z8)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      th5=z1*(7200.*z7*x*x+19200.*z7*z7*z7*x+3840.*z7*z7*z7*z7*z7)
     1  -z2*(2880.*z7*x*y-720.*z8*x*x+3840.*z7*z7*z7*y
     1       -5760.*z8*z7*z7*x-1920.*z7*z7*z7*z7*z8)
     1 +z3*(720.*z7*y*y-720.*z8*x*y-2880.*z8*z7*z7*y
     1        +1440.*z8*z8*z7*x+960.*z8*z8*z7*z7*z7)
     1 -z4*(-360.*z8*y*y+1440.*z7*z8*z8*y-240.*z8*z8*z8*x
     1       -480.*z7*z7*z8*z8*z8)
     1 +z5*240.*z8*z8*z8*(-2.*y+z7*z8)+z6*120.*z8*z8*z8*z8*z8
      end
      function th6(x,y,z1,z2,z3,z4,z5,z7,z8)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      th6=z1*(7200.*x*x+86400.*z7*z7*x+57600.*z7*z7*z7*z7)
     1  -z2*(2880.*x*y+17280.*z7*z7*y-17280.*z8*z7*x
     1       -23040.*z8*z7*z7*z7)
     1 +z3*(720.*y*y-8640.*z8*z7*y+2160.*z8*z8*x+8640.*z8*z8*z7*z7)
     1 -z4*(2160.*z8*z8*y-2880.*z7*z8*z8*z8)
     1 +z5*720.*z8*z8*z8*z8
      end
      function th7(x,y,z1,z2,z3,z4,z7,z8)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      th7=z1*(201600.*z7*x+403200.*z7*z7*z7)
     1  -z2*(40320.*z7*y-20160.*z8*x-120960.*z8*z7*z7)
     1 +z3*(-10080.*z8*y+30240.*z8*z8*z7)
     1 +z4*5040.*z8*z8*z8
      end


      function ti0(x,y,z1,z2,z3,z4,z5,z6,z7)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      ti0=x**6.*z1-x**5.*y*z2+x**4.*y*y*z3-(x*y)**3.*z4+x*x*y**4.*z5
	ti0=ti0-x*y**5.*z6+y**6.*z7
      end
	function ti1(x,y,z1,z2,z3,z4,z5,z6,z7,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      ti1=12.*x**5.*z1*ze-z2*x**4.*(10.*ze*y-zb*x)
      ti1=ti1+z3*2.*x**3.*y*(4.*ze*y-zb*x)
      ti1=ti1-3.*z4*x*x*y*y*(2.*ze*y-zb*x)
	ti1=ti1+4.*x*y*y*y*z5*(y*ze-zb*x)
	ti1=ti1-z6*y**4.*(2.*ze*y-5.*zb*x)-6.*z7*zb*y**5.
      end
      function ti2(x,y,z1,z2,z3,z4,z5,z6,z7,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      ti2=12.*z1*x**4.*(x+10.*ze*ze)
     1 -10.*z2*x**3.*(x*y+8.*ze*ze*y-2.*ze*zb*x)
     1 +2.*z3*x*x*(4.*x*y*y+24.*(ze*y)**2.-16.*ze*zb*x*y+x*x*zb*zb)
     1 -6.*z4*x*y*(x*y*y+4.*ze*ze*y*y-6.*ze*zb*x*y+zb*zb*x*x)
     1 +4.*z5*y*y*(x*y*y+2.*ze*ze*y*y-8.*ze*zb*x*y+3.*(zb*x)**2.)
     1 -2.*z6*y**3.*(y*y-10.*ze*zb*y+10.*zb*zb*x)+30.*z7*zb*zb*y**4.
       end
      function ti3(x,y,z1,z2,z3,z4,z5,z6,z7,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      ti3=120.*z1*x**3.*ze*(3.*x+8.*ze*ze)
     1 -10.*z2*x*x*(24.*ze*x*y-3.*zb*x*x+48.*ze**3.*y-24.*ze*ze*zb*x)
     1 +48.*z3*x*(3.*ze*x*y*y-zb*x*x*y+4.*ze**3.*y*y-6.*ze*ze*zb*x*y
     1            +ze*(zb*x)**2.)
     1 -6.*z4*(12.*ze*x*y**3.+8.*(ze*y)**3.-9.*zb*(x*y)**2.
     1         -36.*ze*ze*zb*x*y*y+18.*ze*zb*zb*x*x*y-(zb*x)**3.)
     1 +24.*z5*y*(ze*y**3.-2.*zb*x*y*y-4.*ze*ze*zb*y*y
     1 +6.*ze*zb*zb*x*y-zb**3.*x*x)
     1 -10.*z6*y**2.*(-3.*zb*y*y+12.*ze*zb*zb*y-6.*zb**3.*x)
     1 -120.*z7*(zb*y)**3.
       end
      function ti4(x,y,z1,z2,z3,z4,z5,z6,z7,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      ti4=360.*z1*x*x*(x*x+16.*ze*ze*x+16.*ze**4.)
     1 -240.*z2*x*(x*x*y+12.*ze*ze*x*y-4.*ze*zb*x*x+8.*ze**4.*y
     1         -8.*ze**3.*zb*x)
     1 +48.*z3*(3.*(x*y)**2.+24.*(ze*y)**2.*x-24.*ze*zb*x*x*y
     1 +2.*zb*zb*x**3.+8.*ze**4.*y*y-32.*ze**3.*zb*x*y
     1 +12.*(ze*zb*x)**2.)
     1 -72.*z4*(y**3.*(x+4.*ze*ze)-12.*ze*zb*x*y*y-8.*ze**3.*zb*y*y
     1     +3.*(zb*x)**2.*y+12.*(ze*zb)**2.*x*y-2.*ze*zb**3.*x*x)
     1 +24.*z5*(y**3.*(y-16.*ze*zb)+12.*(zb*y)**2.*x+24.*(ze*zb*y)**2.
     1 -16.*ze*zb**3.*x*y+zb**4.*x*x)
     1 -240.*z6*y*zb*zb*(y*y-2.*ze*zb*y+x*.5*zb*zb)+360.*z7*zb**4.*y*y
       end
      function ti5(x,y,z1,z2,z3,z4,z5,z6,z7,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      ti5=2880.*z1*x*ze*(5.*x*x+20.*ze*ze*x+8.*ze**4.)
     1 -240.*z2*(30.*ze*x*x*y-5.*zb*x**3.+80.*ze**3.*x*y
     1 -60.*ze*ze*zb*x*x+16.*ze**5.*y-40.*ze**4.*zb*x)
     1 +480.*z3*(6.*ze*x*y*y-3.*zb*x*x*y+8.*ze**3.*y*y
     1     -24.*ze*ze*zb*x*y+6.*ze*zb*zb*x*x-8.*ze**4.*zb*y
     1          +8.*ze**3.*zb*zb*x)
     1 -360.*z4*(2.*ze*y**3.-3.*zb*x*y*y-12.*ze*ze*zb*y*y
     1      +12.*ze*zb*zb*x*y-zb**3.*x*x-4.*ze*ze*zb**3.*x
     1       +8.*ze**3.*zb*zb*y)
     1 +240.*z5*(-2.*zb*y**3.+12.*ze*zb*zb*y*y-8.*ze*ze*zb**3.*y
     1        -4.*zb**3.*x*y+2.*ze*zb**4.*x)
     1 -120.*z6*zb*(-10.*zb*zb*y*y+10.*ze*zb**3.*y-zb**4.*x)
     1 -720.*z7*zb**5.*y
       end
      function ti6(x,y,z1,z2,z3,z4,z5,z6,z7,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      ti6=2880.*z1*(5.*x**3.+90.*(ze*x)**2.+120.*x*ze**4.+16.*ze**6.)
     1 -1440.*z2*(5.*x*x*y+60.*ze*ze*x*y-30.*ze*zb*x**2.+40.*ze**4.*y
     1            -80.*ze**3.*zb*x-16.*ze**5.*zb)
     1 +2880.*z3*(x*y*y+6.*(ze*y)**2.-12.*ze*zb*x*y+1.5*(zb*x)**2.
     1-16.*ze**3.*zb*y+12.*x*(ze*zb)**2.+4.*ze**4.*zb*zb)
     1 -720.*z4*(y**3.-18.*ze*zb*y*y+9.*zb*zb*x*y+36.*y*(ze*zb)**2.
     1  -12.*ze*x*zb**3.-8.*(ze*zb)**3.)
     1 +5760.*z5*(.75*(zb*y)**2.-2.*ze*zb**3.*y+.5*ze*ze*zb**4.
     1     +.25*zb**4.*x)
     1 -720.*z6*zb**4.*(5.*y-2.*ze*zb)+720.*z7*zb**6.
       end

      function tj0(x,y,z1,z2,z3,z4,z5,z6,z7,z8)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tj0=x**7.*z1-x**6.*y*z2+x**5.*y*y*z3-x**4.*y**3.*z4
     1 +x**3.*y**4.*z5-x*x*y**5.*z6+x*y**6.*z7-y**7.*z8
      end
      function tj1(x,y,z1,z2,z3,z4,z5,z6,z7,z8,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tj1=14.*x**6.*z1*ze-z2*x**5.*(12.*ze*y-zb*x)
     1 +z3*2.*x**4.*y*(5.*ze*y-zb*x)-z4*x**3.*y*y*(8.*ze*y-3.*zb*x)
     1 +x*x*y*y*y*z5*(6.*y*ze-4.*zb*x)-z6*x*y**4.*(4.*ze*y-5.*zb*x)
     1 +z7*y**5.*(2.*ze*y-6.*zb*x)+z8*7.*zb*y**6.
      end
      function tj2(x,y,z1,z2,z3,z4,z5,z6,z7,z8,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tj2=14.*x**5.*z1*(x+12.*ze*ze)
     1  -12.*z2*x**4.*(x*y+10.*ze*ze*y-2.*zb*ze*x)
     1 +z3*x**3.*(10.*x*y*y+80.*ze*ze*y*y-40.*ze*zb*x*y+2.*zb*zb*x*x)
     1 -z4*x**2.*y*(8.*x*y*y+48.*ze*ze*y*y-48.*ze*zb*x*y+6.*zb*zb*x*x)
     1 +x*y*y*z5*(6.*x*y*y+24.*ze*ze*y*y-48.*ze*zb*x*y+12.*zb*zb*x*x)
     1 -z6*(4.*x*y**5.+8.*ze*ze*y**5.-40.*ze*zb*x*y**4.
     1 +20.*zb*zb*x*x*y**3.)
     1 +z7*y**4.*(2.*y*y-24.*ze*zb*y+30.*zb*zb*x)-z8*42.*zb*zb*y**5.
      end
      function tj3(x,y,z1,z2,z3,z4,z5,z6,z7,z8,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tj3=168.*z1*ze*x**4.*(3.*x+10.*ze*ze)-24.*z2*(15.*ze*x**4.*y
     1 -1.5*zb*x**5.-15.*ze*ze*zb*x**4.+40.*ze**3.*x**3.*y)
     1 +120.*z3*(2.*ze*x**3.*y*y-.5*zb*x**4.*y+4.*ze**3.*(x*y)**2.
     1 -4.*ze*ze*zb*x**3.*y+.5*ze*zb*zb*x**4.)
     1 -48.*z4*(3.*ze*x*x*y**3.-1.5*zb*x**3.*y*y+4.*ze**3.*x*y**3.
     1 -9.*ze*ze*zb*(x*y)**2.+3.*ze*zb*zb*x**3.*y-.125*zb**3.*x**4.)
     1 +24.*z5*(3.*ze*x*y**4.-3.*zb*x**2.*y**3.+2.*ze**3.*y**4.
     1 -12.*ze*ze*zb*x*y**3.+9.*ze*zb*zb*(x*y)**2.
     1 -zb**3.*x**3.*y)
     1 -24.*z6*(ze*y**5.-2.5*zb*x*y**4.-5.*ze*ze*zb*y**4.
     1 +10.*ze*zb*zb*x*y**3.-2.5*zb**3.*(x*y)**2.)
     1 +24.*z7*(-1.5*zb*y**5.+7.5*ze*zb*zb*y**4.-5.*zb**3.*x*y**3.)
     1 +210.*z8*zb**3.*y**4.
      end
      function tj4(x,y,z1,z2,z3,z4,z5,z6,z7,z8,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tj4=168.*z1*(3.*x**5.+60.*ze*ze*x**4.+80.*ze**4.*x**3.)
     1-120.*z2*(3.*x**4.*y+48.*ze*ze*x**3.*y-12.*ze*zb*x**4.
     1 -32.*ze**3.*zb*x**3.+48.*ze**4.*x*x*y)
     1+240.*z3*(x**3.*y*y+12.*(ze*x*y)**2.-8.*ze*zb*x**3.*y
     1 +.5*zb*zb*x**4.+8.*ze**4.*x*y*y-16.*ze**3.*zb*x*x*y
     1 +4.*(ze*zb)**2.*x**3.)     
     1 -48.*z4*(3.*x*x*y**3.+24.*ze*ze*x*y**3.-36.*ze*zb*(x*y)**2.
     1 +6.*zb*zb*x**3.*y+8.*ze**4.*y**3.-48.*ze**3.*zb*x*y*y
     1 +36.*(ze*zb*x)**2.*y-4.*ze*(zb*x)**3.)
     1 +24.*z5*(3.*x*y**4.+12.*ze*ze*y**4.-48.*ze*zb*x*y**3.
     1  +18.*(zb*x*y)**2.-32.*ze**3.*zb*y**3.+72.*(ze*zb)**2.*x*y*y
     1  -24.*ze*zb**3.*x*x*y+zb**4.*x**3.)
     1 -24.*z6*(y**5.-20.*ze*zb*y**4.+40.*(ze*zb)**2.*y**3.
     1 +20.*zb*zb*x*y**3.-40.*ze*zb**3.*x*y*y+5.*zb**4.*x*x*y)
     1 +240.*z7*(1.5*zb*zb*y**4.-4.*ze*(zb*y)**3.+1.5*zb**4.*x*y*y)
     1 -840.*z8*zb**4.*y**3.
      end
      function tj5(x,y,z1,z2,z3,z4,z5,z6,z7,z8,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tj5=1680.*z1*(15.*ze*x**4.+80.*(ze*x)**3.+48.*ze**5.*x*x)
     1 -360.*z2*(40.*ze*x**3.*y-5.*zb*x**4.+160.*ze**3.*x*x*y
     1 -80.*ze*ze*zb*x**3.-80.*ze**4.*zb*x*x+64.*ze**5.*x*y)
     1 +240.*z3*(30.*ze*(x*y)**2.-10.*zb*x**3.*y+80.*ze**3.*x*y*y
     1 -120.*ze*ze*zb*x*x*y+20.*ze*zb*zb*x**3.+16.*ze**5.*y*y
     1 -80.*ze**4.*zb*x*y+40.*ze**3.*(zb*x)**2.)
     1 -48.*z4*(60.*ze*x*y**3.-45.*zb*(x*y)**2.+48.*(ze*y)**3.
     1 -360.*ze*ze*zb*x*y*y+180.*ze*zb*zb*x*x*y-10.*(zb*x)**3.
     1 +32.*(ze*y)**3.-120.*ze**4.*zb*y*y+240.*ze**3.*zb*zb*x*y
     1 -60.*ze*ze*zb**3.*x*x)
     1 +24.*z5*(30.*ze*y**4.-60.*zb*x*y**3.-240.*ze*ze*zb*y**3.
     1 +360.*ze*zb*zb*x*y*y-60.*zb**3.*x*x*y+240.*ze**3.*zb*zb*y*y
     1 -240.*ze*ze*zb**3.*x*y+30.*ze*zb**4.*x*x)
     1-24.*z6*(-25.*zb*y**4.+200.*ze*zb*zb*y**3.-200.*ze*ze*zb**3.*y*y
     1 -100.*zb**3.*x*y*y+100.*ze*zb**4.*x*y-5.*zb**5.*x*x)
     1 +240.*z7*(-10.*(zb*y)**3.+15.*ze*zb**4.*y*y-3.*zb**5.*x*y)
     1 +840.*z8*3.*zb**5.*y*y
      end
      function tj6(x,y,z1,z2,z3,z4,z5,z6,z7,z8,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tj6=5040.*z1*(5.*x**4.+120.*ze*ze*x**3.+240.*ze**4.*x*x
     1 +64.*ze**6.*x)
     1 -2880.*z2*(5.*x**3.*y+90.*ze*ze*x*x*y-30.*ze*zb*x**3.
     1+120.*ze**4.*x*y-120.*ze**3.*zb*x*x-48.*ze**5.*zb*x+16.*ze**6.*y)
     1 +1440.*z3*(5.*(x*y)**2.+60.*ze*ze*x*y*y-60.*ze*zb*x*x*y
     1 +5.*zb*zb*x**3.+40.*ze**4.*y*y-160.*ze**3.*zb*x*y
     1 +60.*(ze*zb*x)**2.-32.*ze**5.*zb*y+40.*ze**4.*zb*zb*x)
     1 -192.*z4*(15.*x*y**3.+66.*ze*ze*y**3.-270.*ze*zb*x*y*y
     1 +.5*135.*zb*zb*x*x*y-360.*ze**3.*zb*y*y+540.*ze*ze*zb*zb*x*y
     1 -90.*ze*zb**3.*x*x+24.*ze*ze*y**3.+180.*ze**4.*zb*zb*y
     1 -120.*(ze*zb)**3.*x)
     1 +144.*z5*(5.*y**4.-120.*ze*zb*y**3.+360.*(ze*zb*y)**2.
     1 +90.*zb*zb*x*y*y-240.*ze*zb**3.*x*y+15.*zb**4.*x*x
     1 -160.*(ze*zb)**3.*y+60.*ze*ze*zb**4.*x)
     1 -192.*z6*(37.5*zb*zb*y**3.-150.*ze*zb**3.*y*y
     1 +75.*ze*ze*zb**4.*y+37.5*zb**4.*x*y-15.*ze*zb**5.*x)
     1 +720.*z7*(10.*zb**4.*y*y+5.*zb**4.*y*y-12.*ze*zb**5.*y
     1 +zb**6.*x)
     1 -5040.*z8*zb**6.*y
      end

      function tk0(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tk0=x**8.*z1-x**7.*y*z2+x**6.*y*y*z3-x**5.*y**3.*z4
     1 +(x*y)**4.*z5-x**3.*y**5.*z6+x*x*y**6.*z7-x*y**7.*z8+y**8.*z9
      end
      function tk1(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tk1=16.*x**7.*z1*ze-z2*x**6.*(14.*ze*y-zb*x)
     1 +z3*2.*x**5.*y*(6.*ze*y-zb*x)-z4*x**4.*y*y*(10.*ze*y-3.*zb*x)
     1 +(x*y)**3.*z5*(8.*y*ze-4.*zb*x)-z6*x*x*y**4.*(6.*ze*y-5.*zb*x)
     1 +z7*x*y**5.*(4.*ze*y-6.*zb*x)-z8*y**6.*(2.*ze*y-7.*zb*x)
     1 -8.*z9*zb*y**7.
      end
      function tk2(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tk2=16.*z1*(x**7.+14.*ze*ze*x**6.)
     1 -14.*z2*(x**6.*y+12.*ze*ze*x**5.*y-2.*ze*zb*x**6.)
     1 +2.*z3*(6.*x**5.*y*y+60.*ze*ze*x**4.*y*y-24.*ze*zb*x**5.*y
     1 +zb*zb*x**6.)
     1 -2.*z4*(5.*x**4.*y**3.+40.*ze*ze*(x*y)**3.-30.*ze*zb*x**4.*y*y
     1 +3.*zb*zb*x**5.*y)
     1 +8.*z5*(x**3.*y**4.+6.*ze*ze*x*x*y**4.-8.*ze*zb*(x*y)**3.
     1 +1.5*zb*zb*x**4.*y*y)
     1 -2.*z6*(3.*x*x*y**5.+12.*ze*ze*x*y**5.-30.*ze*zb*x*x*y**4.
     1 +10.*zb*zb*(x*y)**3.)
     1 +2.*z7*(2.*x*y**6.+4.*ze*ze*y**6.-24.*ze*zb*x*y**5.
     1 +15.*zb*zb*x*x*y**4.)
     1 -2.*z8*(y**7.-14.*ze*zb*y**6.+21.*zb*zb*x*y**5.)
     1 +56.*z9*zb*zb*y**6.
      end
      function tk3(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tk3=672.*z1*(ze*x**6.+4.*ze**3.*x**5.)
     1 -42.*z2*(12.*ze*x**5.*y-zb*x**6.+40.*ze**3.*x**4.*y
     1 -12.*ze*ze*zb*x**5.)
     1 +24.*z3*(15.*ze*x**4.*y*y-3.*zb*x**5.*y+40.*ze**3.*x**3.*y*y
     1        -30.*ze*ze*zb*x**4.*y+3.*ze*zb*zb*x**5.)
     1 -6.*z4*(40.*ze*(x*y)**3.-15.*zb*x**4.*y*y+80.*ze**3.*x*x*y**3.
     1    -120.*ze*ze*zb*x**3.*y*y+30.*ze*zb*zb*x**4.*y-zb**3.*x**5.)
     1 +24.*z5*(6.*ze*x*x*y**4.-4.*zb*(x*y)**3.+8.*ze**3.*x*y**4.
     1 -24.*ze*ze*zb*x*x*y**3.+12.*ze*zb*zb*x**3.*y*y-zb**3.*x**4.*y)
     1 -12.*z6*(6.*ze*x*y**5.-7.5*zb*x*x*y**4.+4.*ze**3.*y**5.
     1 -30.*ze*ze*zb*x*y**4.+30.*ze*zb*zb*x*x*y**3.-5.*(zb*x)**3.*y*y)
     1 +24.*z7*(ze*y**6.-3.*zb*x*y**5.-6.*ze*ze*zb*y**5.
     1        +15.*ze*zb*zb*x*y**4.-5.*zb**3.*x*x*y**3.)
     1 -84.*z8*(-.5*zb*y**6.+3.*ze*zb*zb*y**5.-2.5*zb**3.*x*y**4.)
     1 -336.*z9*zb**3.*y**5.
      end
      function tk4(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tk4=672.*z1*(x**6.+24.*ze**2.*x**5.+40.*(ze*x)**4.)
     1 -42.*z2*(12.*x**5.*y+240.*ze*ze*x**4.*y-24.*ze*zb*x**5.
     1 +320.*ze**4.*x**3.*y-160.*ze**3.*zb*x**4.-24.*ze*zb*x**5.)
     1 +24.*z3*(15.*x**4.*y*y+240.*ze*ze*x**3.*y*y-120.*ze*zb*x**4.*y
     1 +6.*zb*zb*x**5.+240.*ze**4.*(x*y)**2.-320.*ze**3.*zb*x**3.*y
     1 +60.*ze*ze*zb*zb*x**4.)
     1 -6.*z4*(40.*(x*y)**3.+480.*ze*ze*x*x*y**3.-480.*ze*zb*x**3.*y*y
     1  +60.*zb*zb*x**4.*y+320.*ze**4.*x*y**3.-960.*ze**3.*zb*(x*y)**2.
     1  +480.*(ze*zb)**2.*x**3.*y-40.*ze*zb**3.*x**4.)
     1 +24.*z5*(6.*x*x*y**4.+48.*ze*ze*x*y**4.-96.*ze*zb*x*x*y**3.
     1 +24.*zb*zb*x**3.*y*y+16.*(ze*y)**4.-128.*ze**3.*zb*x*y**3.
     1 +144.*(ze*zb*x*y)**2.-32.*ze*(zb*x)**3.*y+(zb*x)**4.)
     1 -12.*z6*(6.*x*y**5.+24.*ze*ze*y**5.-120.*ze*zb*x*y**4.
     1+60.*zb*zb*x*x*y**3.-80.*ze**3.*zb*y**4.+240.*ze*ze*zb*zb*x*y**3.
     1 -120.*ze*zb**3.*(x*y)**2.+10.*zb**4.*x**3.*y)
     1 +24.*z7*(y**6.-24.*ze*zb*y**5.+30.*zb*zb*x*y**4.
     1 +60.*(ze*zb)**2.*y**4.-80.*ze*zb**3.*x*y**3.
     1 +15.*zb**4.*(x*y)**2.)
     1 -84.*z8*(6.*zb*zb*y**5.-20.*ze*zb**3.*y**4.+10.*zb**4.*x*y**3.)
     1 +1680.*z9*(zb*y)**4.
      end
      function tk5(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tk5=13440.*z1*(3.*ze*x**5.+20.*ze**3.*x**4.+16.*ze**5.*x**3.)
     1 -840.*z2*(30.*ze*x**4.*y-3.*zb*x**5.+160.*(ze*x)**3.*y
     1 -60.*ze*ze*zb*x**4.+96.*ze**5.*x*x*y-80.*ze**4.*zb*x**3.)
     1 +240.*z3*(60.*ze*x**3.*y*y-15.*zb*x**4.*y+240.*ze**3.*(x*y)**2.
     1 -240.*ze*ze*zb*x**3.*y+30.*ze*zb*zb*x**4.+96.*ze**5.*x*y*y
     1 -240.*ze**4.*zb*x*x*y+80.*ze**3.*zb*zb*x**3.)
     1 -240.*z4*(30.*ze*x*x*y**3.-15.*zb*x**3.*y*y+80.*ze**3.*x*y**3.
     1 -180.*ze*ze*zb*(x*y)**2.+60.*ze*zb*zb*x**3.*y-2.5*zb**3.*x**4.
     1 +16.*ze**5.*y**3.-120.*ze**4.*zb*x*y*y+120.*ze**3.*zb*zb*x*x*y
     1 -20.*ze*ze*(zb*x)**3.)
     1 +960.*z5*(3.*ze*x*y**4.-3.*zb*x*x*y**3.+4.*ze**3.*y**4.
     1 -24.*ze*ze*zb*x*y**3.+18.*ze*zb*zb*(x*y)**2.-2.*zb**3.*x**3.*y
     1-8.*ze**4.*zb*y**3.+24.*ze**3.*zb*zb*x*y*y-12.*ze*ze*zb**3.*x*x*y
     1 +ze*zb**4.*x**3.)
     1 -120.*z6*(6.*ze*y**5.-15.*zb*x*y**4.-60.*ze*ze*zb*y**4.
     1 +120.*ze*zb*zb*x*y**3.-30.*zb**3.*(x*y)**2.+80.*(ze*y)**3.*zb*zb
     1 -120.*ze*ze*zb**3.*x*y*y+30.*ze*zb**4.*x*x*y-zb**5.*x**3.)
     1 +48.*z7*(-15.*zb*y**5.+150.*ze*zb*zb*y**4.-100.*(zb*y)**3.*x
     1 -200.*ze*ze*(zb*y)**3.+150.*ze*zb**4.*x*y*y-15.*zb**5.*x*x*y)
     1 -840.*z8*(-5.*zb**3.*y**4.+10.*ze*zb**4.*y**3.-3.*zb**5.*x*y*y)
     1 -6720.*z9*zb**5.*y**3.
      end
      function tk6(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tk6=40320.*z1*(x**5.+30.*ze*ze*x**4.+80.*ze**4.*x**3.
     1  +32.*ze**6.*x*x)
     1 -5040.*z2*(5.*x**4.*y+120.*ze*ze*x**3.*y-30.*ze*zb*x**4.
     1 +240.*ze**4.*x*x*y-160.*(ze*x)**3.*zb+64.*ze**6.*x*y
     1 -96.*ze**5.*zb*x*x)
     1 +720.*z3*(20.*x**3.*y*y+360.*(ze*x*y)**2.-240.*ze*zb*x**3.*y
     1 +15.*zb*zb*x**4.+480.*ze**4.*x*y*y-960.*ze**3.*zb*x*x*y
     1 +240.*ze*ze*zb*zb*x**3.+64.*ze**6.*y*y-384.*ze**5.*zb*x*y
     1 +240.*ze**4.*zb*zb*x*x)
     1 -1440.*z4*(5.*x*x*y**3.+60.*ze*ze*x*y**3.-90.*ze*zb*x*x*y*y
     1 +15.*zb*zb*x**3.*y+40.*ze**4.*y**3.-240.*ze**3.*zb*x*y*y
     1 +180.*ze*ze*zb*zb*x*x*y-20.*ze*(zb*x)**3.-48.*ze**5.*zb*y*y
     1 +120.*ze**4.*zb*zb*x*y-40.*(ze*zb)**3.*x*x)
     1 +2880.*z5*(x*y**4.+6.*ze*ze*y**4.-24.*ze*zb*x*y**3.
     1 +9.*zb*zb*x*x*y*y+72.*ze*ze*zb*zb*x*y*y-32.*(ze*y)**3.*zb
     1 -24.*ze*zb**3.*x*x*y+zb**4.*x**3.+24.*ze**4.*zb*zb*y*y
     1 -32.*(ze*zb)**3.*x*y+6.*ze*ze*zb**4.*x*x)
     1 -720.*z6*(y**5.-30.*ze*zb*y**4.+30.*zb*zb*x*y**3.
     1 +120.*ze*ze*zb*zb*y**3.-120.*ze*zb**3.*x*y*y+15.*zb**4.*x*x*y
     1 -80.*(ze*zb)**3.*y*y+60.*ze*ze*zb**4.*x*y-6.*ze*zb**5.*x*x)
     1 +720.*z7*(15.*zb*zb*y**4.-80.*ze*(zb*y)**3.+30.*zb**4.*x*y*y
     1 +60.*ze*ze*zb**4.*y*y-24.*ze*zb**5.*x*y+zb**6.*x*x)
     1 -5040.*z8*(5.*zb**4.*y**3.-6.*ze*zb**5.*y*y+zb**6.*x*y)
     1 +20160.*z9*zb**6.*y*y
      end

      function tl0(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tl0=x**9.*z1-x**8.*y*z2+x**7.*y*y*z3-x**6.*y**3.*z4
     1 +x**5.*y**4.*z5-x**4.*y**5.*z6+x**3.*y**6.*z7-x*x*y**7.*z8
     1 +x*y**8.*z9-y**9.*z10
      end
      function tl1(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tl1=18.*ze*x**8.*z1-z2*x**7.*(16.*ze*y-zb*x)
     1 +z3*2.*x**6.*y*(7.*ze*y-zb*x)
     1 -z4*3.*x**5.*y*y*(4.*ze*y-zb*x)
     1 +z5*2.*x**4.*y**3.*(5.*ze*y-2.*zb*x)
     1 -z6*x**3.*y**4.*(8.*ze*y-5.*zb*x)
     1 +z7*6.*x*x*y**5.*(ze*y-zb*x)
     1 -z8*x*y**6.*(4.*ze*y-7.*zb*x)
     1 +z9*2.*y**7.*(ze*y-4.*zb*x)+9.*z10*zb*y**8.
      end
      function tl2(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tl2=18.*x**7.*z1*(x+16.*ze*ze)
     1 -16.*z2*x**6.*(x*y+14.*ze*ze*y-2.*ze*zb*x)
     1 +z3*2.*x**5.*(7.*x*y*y+84.*ze*ze*y*y-28.*ze*zb*x*y+zb*zb*x*x)
     1 -z4*6.*x**4.*y*(2.*x*y*y+20.*ze*ze*y*y-12.*ze*zb*x*y+zb*zb*x*x)
     1 +z5*2.*x**3.*y*y*(5.*x*y*y+40.*ze*ze*y*y-40.*ze*zb*x*y
     1 +6.*zb*zb*x*x)
     1 -4.*z6*x*x*y**3.*(2.*x*y*y+12.*ze*ze*y*y-20.*ze*zb*x*y
     1 +5.*zb*zb*x*x)
     1 +z7*6.*x*y**4.*(x*y*y+4.*ze*ze*y*y-12.*ze*zb*x*y+5.*zb*zb*x*x)
     1 -2.*z8*y**5.*(2.*x*y*y+4.*ze*ze*y*y-28.*ze*zb*x*y+21.*zb*zb*x*x)
     1 +z9*2.*y**6.*(y*y-16.*ze*zb*y+28.*zb*zb*x)-72.*z10*zb*zb*y**7.
      end
      function tl3(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tl3=288.*x**6.*z1*ze*(3.*x+14.*ze*ze)
     1 -48.*z2*x**5.*(14.*ze*x*y-zb*x*x+56.*ze**3.*y-14.*ze*ze*zb*x)
     1 +84.*z3*x**4.*(6.*ze*x*y*y-zb*x*x*y+20.*ze**3.*y*y
     1 -12.*ze*ze*zb*x*y+ze*zb*zb*x*x)
     1 -z4*6.*x**3.*(60.*ze*x*y**3.-18.*zb*x*x*y*y+160.*(ze*y)**3.
     1 -180.*ze*ze*zb*x*y*y+36.*ze*zb*zb*x*x*y-(zb*x)**3.)
     1 +z5*24.*x*x*y*(10.*ze*x*y**3.-5.*zb*x*x*y*y+20.*ze**3.*y*y*y
     1 -40.*ze*ze*zb*x*y*y+15.*ze*zb*zb*x*x*y-(zb*x)**3.)
     1 -12.*z6*x*y*y*(12.*ze*x*y*y*y-10.*zb*x*x*y*y+16.*(ze*y)**3.
     1 -60.*ze*ze*zb*x*y*y+40.*ze*zb*zb*x*x*y-5.*zb**3.*x**3.)
     1 +12.*z7*y**3.*(6.*ze*x*y**3.-9.*zb*x*x*y*y+4.*(ze*y)**3.
     1 -36.*ze*ze*zb*x*y*y+45.*ze*zb*zb*x*x*y-10.*(zb*x)**3.)
     1 -6.*z8*y**4.*(4.*ze*y**3.-14.*zb*x*y*y-28.*ze*ze*zb*y*y
     1 +84.*ze*zb*zb*x*y-35.*zb**3.*x*x)
     1 +48.*z9*y**5.*(-zb*y*y+7.*ze*zb*zb*y-7.*zb**3.*x)
     1 +504.*z10*zb*zb*zb*y**6.
      end
      function tl4(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tl4=864.*x**5.*z1*(x*x+28.*ze*ze*x+56.*ze**4.)
     1 -672.*z2*x**4.*(x*x*y+24.*ze*ze*x*y-4.*ze*zb*x*x+40.*ze**4.*y
     1 -16.*ze**3.*zb*x)
     1 +84.*z3*x**3.*(6.*(x*y)**2.+120.*ze*ze*x*y*y-48.*ze*zb*x*x*y
     1 +zb*zb*x**3.+160.*ze**4.*y*y-160.*ze**3.*zb*x*y+24.*(ze*zb*x)**2.
     1 +zb*zb*x**3.)
     1 -72.*z4*x**2.*(5.*x*x*y**3.+80.*ze*ze*x*y**3.-60.*ze*zb*x*x*y*y
     1 +6.*zb*zb*x**3.*y+80.*ze**4.*y**3.-160.*ze**3.*zb*x*y*y
     1 +60.*ze*ze*zb*zb*x*x*y-4.*ze*(zb*x)**3.)
     1 +24.*z5*(10.*x**3.*y**4.+120.*ze*ze*x*x*y**4.
     1 -160.*ze*zb*(x*y)**3.+30.*zb*zb*x**4.*y*y+80.*ze**4.*x*y**4.
     1 -320.*ze**3.*zb*x*x*y**3.+240.*ze*ze*zb*zb*x**3.*y*y
     1 -40.*ze*zb**3.*x**4.*y+zb**4.*x**5.)
     1 -24.*z6*(6.*x*x*y**5.+48.*ze*ze*x*y**5.-120.*ze*zb*x*x*y**4.
     1 +40.*zb*zb*(x*y)**3.+16.*ze**4.*y**5.-160.*ze**3.*zb*x*y**4.
     1 +240.*ze*ze*zb*zb*x*x*y**3.-80.*ze*(zb*x)**3.*y*y
     1 +5.*(zb*x)**4.*y)
     1 +24.*z7*(3.*x*y**6.+12.*ze*ze*y**6.-72.*ze*zb*x*y**5.
     1+45.*zb*zb*x*x*y**4.-48.*ze**3.*zb*y**5.+180.*ze*ze*zb*zb*x*y**4.
     1 -120.*ze*(zb*y)**3.*x*x+15.*zb**4.*x**3.*y*y)
     1 -24.*z8*(y**7.-28.*ze*zb*y**6.+42.*zb*zb*x*y**5.
     1 +84.*ze*ze*zb*zb*y**5.-140.*ze*zb**3.*x*y**4.
     1 +35.*zb**4.*x*x*y**3.)
     1 +336.*z9*(2.*zb*zb*y**6.-8.*ze*zb**3.*y**5.+5.*(zb*y)**4.*x)
     1 -3024.*z10*zb**4.*y**5.
      end
      function tl5(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tl5=60480.*z1*(ze*x**6.+8.*ze**3.*x**5.+8.*ze**5.*x**4.)
     1 -3360.*z2*(12.*ze*x**5.*y+80.*ze**3.*x**4.*y-zb*x**6.
     1 -24.*ze*ze*zb*x**5.+64.*ze**5.*x**3.*y-40.*(ze*x)**4.*zb)
     1 +1680.*z3*(15.*ze*x**4.*y*y-3.*zb*x**5.*y+80.*ze**3.*x**3.*y*y
     1 -60.*ze*ze*zb*x**4.*y+6.*ze*zb*zb*x**5.+48.*ze**5.*x*x*y*y
     1 -80.*ze**4.*zb*x**3.*y+20.*ze**3.*zb*zb*x**4.)
     1 -360.*z4*(40.*ze*(x*y)**3.-15.*zb*x**4.*y*y+160.*(ze*y)**3.*x*x
     1 -240.*ze*ze*zb*x**3.*y*y+60.*ze*zb*zb*x**4.*y-2.*zb**3.*x**5.
     1 +64.*ze**5.*x*y**3.-240.*ze**4.*zb*x*x*y*y
     1 +160.*(ze*x)**3.*zb*zb*y-20.*ze*ze*zb**3.*x**4.)
     1 +240.*z5*(30.*ze*x*x*y**4.-20.*zb*(x*y)**3.+80.*ze**3.*x*y**4.
     1 -240.*ze*ze*zb*x*x*y**3.+120.*ze*zb*zb*x**3.*y*y
     1 -10.*zb**3.*x**4.*y+16.*ze**5.*y**4.-160.*ze**4.*zb*x*y**3.
     1 +240.*ze**3.*zb*zb*x*x*y*y-80.*ze*ze*zb**3.*x**3.*y
     1 +5.*ze*zb**4.*x**4.)
     1 -120.*z6*(24.*ze*x*y**5.-30.*zb*x*x*y**4.-240.*ze*ze*zb*x*y**4.
     1 +32.*ze**3.*y**5.+240.*ze*zb*zb*x*x*y**3.-40.*(zb*x)**3.*y*y
     1 -80.*(ze*y)**4.*zb+320.*(ze*y)**3.*zb*zb*x
     1 -240.*ze*ze*zb**3.*x*x*y*y+40.*ze*zb**4.*x**3.*y-zb**5.*x**4.)
     1 +144.*z7*(5.*ze*y**6.-15.*zb*x*y**5.-60.*ze*ze*zb*y**5.
     1 +150.*ze*zb*zb*x*y**4.-50.*zb**3.*x*x*y**3.
     1 +100.*ze**3.*zb*zb*y**4.-200.*ze*ze*zb**3.*x*y**3.
     1 +75.*ze*zb**4.*x*x*y*y-5.*zb**5.*x**3.*y)
     1 -168.*z8*(-5.*zb*y**6.+60.*ze*zb*zb*y**5.-50.*zb**3.*x*y**4.
     1 -100.*ze*ze*zb**3.*y**4.+100.*ze*zb**4.*x*y**3.
     1 -15.*zb**5.*x*x*y*y)
     1 +3360.*z9*(-2.*zb**3.*y**5.+5.*ze*(zb*y)**4.-2.*zb**5.*x*y**3.)
     1 +15120.*z10*zb**5.*y**4.
      end
      function tl6(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tl6=60480.*z1*x**3.*(x**3.+36.*ze*ze*x*x+120.*ze**4*x+64.*ze**6.)
     1 -40320.*z2*(x**5.*y+30.*ze*ze*x**4.*y-6.*ze*zb*x**5.
     1 +80.*ze**4.*x**3.*y-40.*ze**3.*zb*x**4.+32.*ze**6.*x*x*y
     1 -32.*ze**5.*zb*x**3.)
     1 +5040.*z3*(5.*x**4.*y*y+120.*ze*ze*x**3.*y*y-60.*ze*zb*x**4.*y
     1 +60.*ze*ze*zb*zb*x**4.+3.*zb*zb*x**5.+240.*ze**4.*x*x*y*y
     1 -320.*(ze*x)**3.*zb*y+64.*ze**6.*x*y*y-192.*ze**5.*zb*x*x*y
     1 +80.*ze**4.*zb*zb*x**3.)
     1-720.*z4*(20.*(x*y)**3.+360.*ze*ze*x*x*y**3.-360.*ze*zb*x**3.*y*y
     1 +45.*zb*zb*x**4.*y+480.*ze**4.*x*y**3.-1440.*ze**3.*zb*x*x*y*y
     1 +720.*ze*ze*zb*zb*x**3.*y-60.*ze*zb**3.*x**4.+64.*ze**6.*y**3.
     1-576.*ze**5.*zb*x*y*y+720.*ze**4.*zb*zb*x*x*y-160.*(ze*zb*x)**3.)
     1 +720.*z5*(10.*x*x*y**4.+120.*ze*ze*x*y**4.-240.*ze*zb*x*x*y**3.
     1 +60.*zb*zb*x**3.*y*y+80.*ze**4.*y**4.-640.*(ze*y)**3.*zb*x
     1 +720.*ze*ze*zb*zb*x*x*y*y-160.*ze*(zb*x)**3.*y+5.*(zb*x)**4.
     1 -128.*ze**5.*zb*y**3.+480.*ze**4.*zb*zb*x*y*y
     1 -320.*(ze*zb)**3.*x*x*y+40.*ze*ze*zb**4.*x**3.)
     1 -2880.*z6*(x*y**5.+6.*ze*ze*y**5.-30.*ze*zb*x*y**4.
     1+15.*zb*zb*x*x*y**3.-40.*ze**3.*zb*y**4.+120.*ze*ze*zb*zb*x*y**3.
     1 -60.*ze*zb**3.*x*x*y*y+5.*zb**4.*x**3.*y+40.*ze**4.*zb*zb*y**3.
     1-80.*(ze*zb)**3.*x*y*y+30.*ze*ze*zb**4.*x*x*y-2.*ze*zb**5.*x**3.)
     1 +720.*z7*(y**6.-36.*ze*zb*y**5.+45.*zb*zb*x*y**4.
     1 +180.*ze*ze*zb*zb*y**4.-240.*ze*(zb*y)**3.*x+45.*zb**4.*x*x*y*y
     1-160.*(ze*zb*y)**3.+180.*ze*ze*zb**4.*x*y*y-36.*ze*zb**5.*x*x*y
     1 +zb**6.*x**3.)
     1 -5040.*z8*(3.*zb*zb*y**5.-20.*ze*zb**3.*y**4.+10.*zb**4.*x*y**3.
     1 +20.*ze*ze*zb**4.*y**3.-12.*ze*zb**5.*x*y*y+zb**6.*x*x*y)
     1 +10080.*z9*(5.*(zb*y)**4.-8.*ze*zb**5.*y**3.+2.*zb**6.*x*y*y)
     1 -60480.*z10*zb**6.*y**3.
      end

    
      function tm0(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,z11)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tm0=x**10.*z1-x**9.*y*z2+x**8.*y*y*z3-x**7.*y**3.*z4
     1 +x**6.*y**4.*z5-x**5.*y**5.*z6+x**4.*y**6.*z7-x**3.*y**7.*z8
     1 +x*x*y**8.*z9-x*y**9.*z10+y**10.*z11
      end
      function tm1(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,z11,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tm1=20.*ze*x**9.*z1-z2*x**8.*(18.*ze*y-zb*x)
     1 +z3*2.*x**7.*y*(8.*ze*y-zb*x)
     1 -z4*x**6.*y*y*(14.*ze*y-3.*zb*x)
     1 +z5*2.*x**5.*y**3.*(6.*ze*y-2.*zb*x)
     1 -z6*x**4.*y**4.*(10.*ze*y-5.*zb*x)
     1 +z7*x**3.*y**5.*(8.*ze*y-6.*zb*x)
     1 -z8*x*x*y**6.*(6.*ze*y-7.*zb*x)
     1 +z9*4.*x*y**7.*(ze*y-2.*zb*x)-z10*y**8.*(2.*ze*y-9.*zb*x)
     1 -10.*z11*zb*y**9.
      end
      function tm2(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,z11,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tm2=20.*z1*x**8.*(x+18.*ze*ze)
     1 -z2*18.*x**7.*(x*y+16.*ze*ze*y-2.*zb*ze*x)
     1 +2.*z3*x**6.*(8.*x*y*y+112.*ze*ze*y*y-32.*ze*zb*x*y+zb*zb*x*x)
     1 -2.*z4*x**5.*y*(7.*x*y*y+84.*ze*ze*y*y-42.*ze*zb*x*y
     1 +3.*zb*zb*x*x)
     1 +12.*z5*x**4.*y**2.*(x*y*y+10.*ze*ze*y*y-8.*ze*zb*x*y+zb*zb*x*x)
     1-10.*z6*(x*y)**3.*(x*y*y+8.*ze*ze*y*y-10.*ze*zb*x*y+2.*zb*zb*x*x)
     1 +2.*z7*x*x*y**4.*(4.*x*y*y+24.*ze*ze*y*y-48.*ze*zb*x*y
     1 +15.*zb*zb*x*x)
     1 -6.*z8*x*y**5.*(x*y*y+4.*ze*ze*y*y-14.*ze*zb*x*y+7.*zb*zb*x*x)
     1 +4.*z9*y**6.*(x*y*y+2.*ze*ze*y*y-16.*ze*zb*x*y+14.*zb*zb*x*x)
     1 -2.*z10*y**7.*(y*y-18.*ze*zb*y+36.*zb*zb*x)
     1 +90.*z11*zb*zb*y**8.
      end
      function tm3(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,z11,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tm3=360.*z1*x**7.*ze*(3.*x+16.*ze*ze)
     1-z2*18.*x**6.*(48.*ze*x*y-3.*zb*x*x+224.*ze**3.*y-48.*ze*ze*zb*x)
     1 +96.*z3*x**5.*(7.*ze*x*y*y-zb*x*x*y+28.*ze**3.*y*y
     1 -14.*ze*ze*zb*x*y+ze*zb*zb*x*x)
     1 -6.*z4*x**4.*(84.*ze*x*y**3.-21.*zb*x*x*y*y+280.*(ze*y)**3.
     1 -252.*ze*ze*zb*x*y*y+42.*ze*zb*zb*x*x*y-(zb*x)**3.)
     1 +24.*z5*x**3.*y*(15.*ze*x*y**3.-6.*zb*(x*y)**2.+40.*(ze*y)**3.
     1 -60.*ze*ze*zb*x*y*y+18.*ze*zb*zb*x*x*y-(zb*x)**3.)
     1-10.*z6*(x*y)**2.*(24.*ze*x*y**3.-15.*zb*x*x*y*y+48.*(ze*y)**3.
     1 -120.*ze*ze*zb*x*y*y+60.*ze*zb*zb*x*x*y-6.*(zb*x)**3.)
     1 +24.*z7*x*y**3.*(6.*ze*x*y**3.-6.*zb*x*x*y*y+8.*(ze*y)**3.
     1 -36.*ze*ze*zb*x*y*y+30.*ze*zb*zb*x*x*y-5.*(zb*x)**3.)
     1 -6.*z8*y**4.*(12.*ze*x*y**3.-21.*zb*x*x*y*y+8.*(ze*y)**3.
     1 -84.*ze*ze*zb*x*y*y+126.*ze*zb*zb*x*x*y-35.*(zb*x)**3.)
     1 +24.*z9*y**5.*(ze*y**3.-4.*zb*x*y*y-8.*ze*ze*zb*y*y
     1 +28.*ze*zb*zb*x*y-14.*zb**3.*x*x)
     1 -18.*z10*y**6.*(-3.*zb*y*y+24.*ze*zb*zb*y-28.*zb**3.*x)
     1 -720.*z11*zb*zb*zb*y**7.
      end
      function tm4(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,z11,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tm4=360.*z1*x**6.*(3.*x*x+96.*ze*ze*x+224.*ze**4.)
     1-z2*288.*x**5.*(3.*x*x*y+84.*ze*ze*x*y-12.*zb*ze*x*x
     1 -56.*ze**3.*zb*x+168.*ze**4.*y)
     1 +96.*z3*x**4.*(7.*x*x*y*y+168.*ze*ze*x*y*y-56.*ze*zb*x*x*y
     1 +2.*zb*zb*x**3.+280.*ze**4.*y*y-224.*ze**3.*zb*x*y
     1 +28.*ze*ze*zb*zb*x*x)
     1 -24.*z4*x**3.*(21.*x*x*y**3.+420.*ze*ze*x*y**3.
     1 -252.*ze*zb*x*x*y*y+21.*zb*zb*x**3.*y+560.*ze**4.*y**3.
     1 -840.*ze**3.*zb*x*y*y+252.*ze*ze*zb*zb*x*x*y-14.*ze*(zb*x)**3.)
     1 +24.*z5*x*x*(15.*x*x*y**4.+240.*ze*ze*x*y**4.
     1 -240.*ze*zb*x*x*y**3.+36.*zb*zb*x**3.*y*y+240.*(ze*y)**4.
     1 -640.*(ze*y)**3.*zb*x+360.*(ze*zb*x*y)**2.-48.*ze*(zb*x)**3.*y
     1 +(zb*x)**4.) 
     1-40.*z6*x*y*(6.*x**2.*y**4.+72.*ze*ze*x*y**4.
     1 -120.*ze*zb*x*x*y**3.+30.*zb*zb*x**3.*y*y-240.*(ze*y)**3.*zb*x
     1 +48.*(ze*y)**4.+240.*(ze*zb*x*y)**2.-60.*ze*(zb*x)**3.*y
     1 +3.*(zb*x)**4.)
     1 +24.*z7*y*y*(6.*x*x*y**4.+48.*ze*ze*x*y**4.-144.*ze*zb*x*x*y**3.
     1 +60.*zb*zb*x**3.*y*y+16.*(ze*y)**4.-192.*(ze*y)**3.*zb*x
     1 +360.*(ze*zb*x*y)**2.-160.*ze*(zb*x)**3.*y+15.*(zb*x)**4.)
     1 -12.*z8*y**3.*(6.*x*y**4.+24.*ze*ze*y**4.-168.*ze*zb*x*y**3.
     1 +126.*(zb*x*y)**2.-112.*(ze*y)**3.*zb+504.*ze*ze*zb*zb*x*y*y
     1 -420.*ze*zb**3.*x*x*y+70.*zb**4.*x**3.)
     1 +24.*z9*y**4.*(y**4.-32.*ze*zb*y**3.+56.*zb*zb*x*y*y
     1 +112.*(ze*zb*y)**2.-224.*ze*zb**3.*x*y+70.*zb**4.*x*x)
     1 -144.*z10*y**5.*(6.*zb*zb*y*y-28.*ze*zb**3.*y+21.*zb**4.*x)
     1 +5040.*z11*zb**4.*y**6.
      end
      function tm5(x,y,z1,z2,z3,z4,z5,z6,z7,z8,z9,z10,z11,ze,zb)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      tm5=5760.*z1*x**5.*ze*(15.*x*x+140.*ze*ze*x+168.*ze**4.)
     1-z2*4320.*x**4.*(14.*ze*x*x*y-zb*x**3.+112.*ze**3.*x*y
     1 -28.*ze*ze*zb*x*x-56.*ze**4.*zb*x+112.*ze**5.*y)
     1 +6720.*z3*x**3.*(6.*ze*x*x*y*y-zb*x**3.*y+40.*ze**3.*x*y*y
     1 -24.*ze*ze*zb*x*x*y+2.*ze*zb*zb*x**3.+32.*ze**5.*y*y
     1 -40.*ze**4.*zb*x*y+8.*ze**3.*zb*zb*x*x)
     1 -168.*z4*x*x*(150.*ze*x*x*y**3.-45.*zb*x**3.*y*y
     1 +800.*(ze*y)**3.*x-900.*ze*ze*zb*x*x*y*y+180.*ze*zb*zb*x**3.*y
     1 -5.*zb**3.*x**4.+480.*ze**5.*y**3.-1200.*ze**4.*zb*x*y*y
     1 +600.*ze**3.*zb*zb*x*x*y-60.*ze*ze*(zb*x)**3.)
     1 +1440.*z5*x*(10.*ze*x*x*y**4.-5.*zb*x**3.*y**3.
     1 +40.*ze**3.*x*y**4.-80.*ze*ze*zb*x*x*y**3.
     1 +30.*ze*zb*zb*x**3.*y*y-2.*zb**3.*x**4.*y+16.*ze**5.*y**4.
     1 -80.*ze**4.*zb*x*y**3.+80.*ze**3.*zb*zb*x*x*y*y
     1 -20.*ze*ze*(zb*x)**3.*y+ze*(zb*x)**4.) 
     1-120.*z6*(60.*ze*x*x*y**5.-50.*zb*x**3.*y**4.+160.*ze**3.*x*y**5.
     1 -600.*ze*ze*zb*x*x*y**4.+400.*ze*zb*zb*(x*y)**3.
     1 -50.*zb**3.*x**4.*y*y+800.*(ze*y)**3.*zb*zb*x*x
     1 -400.*(ze*y)**4.*zb*x+32.*(ze*y)**5.-400.*ze*ze*(zb*x)**3.*y*y
     1 +50.*ze*(zb*x)**4.*y-(zb*x)**5.)
     1+240.*z7*y*(12.*ze*x*y**5.-144.*ze*ze*zb*x*y**4.-18.*zb*x*x*y**4.
     1 +16.*ze**3.*y**5.+180.*ze*zb*zb*x*x*y**3.-40.*(zb*x)**3.*y*y
     1 -48.*(ze*y)**4.*zb+240.*(ze*y)**3.*zb*zb*x
     1 -240.*zb**3.*(ze*x*y)**2.+60.*ze*zb**4.*x**3.*y-3.*zb**5.*x**4.)
     1 -360.*z8*y**2.*(2.*ze*y**5.-7.*zb*x*y**4.-28.*ze*ze*zb*y**4.
     1 +84.*ze*zb*zb*x*y**3.-35.*zb**3.*x*x*y*y+56.*ze**3.*zb*zb*y**3.
     1 -140.*ze*ze*zb**3.*x*y*y+70.*ze*zb**4.*x*x*y-7.*zb**5.*x**3.)
     1 +960.*z9*y**3.*(-zb*y**4.+14.*ze*zb*zb*y**3.-14.*zb**3.*x*y*y
     1 -28.*ze*ze*zb**3.*y*y+35.*ze*zb**4.*x*y-7.*zb**5.*x*x)
     1 -5040.*z10*y**4.*(-2.*zb**3.*y*y+6.*ze*zb**4.*y-3.*zb**5.*x)
     1 -30240.*z11*(zb*y)**5.
      end









      function tcs(a,az,adx,ady,adz,akx,aky,akz,n)
      implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
      dimension us(12)

c NON slater
      api=dacos(-1.d0)
      xi=(0.0d00,1.0d00)
      aps=1./(2.**.5*api)

      al1=akx*akx+aky*aky+akz*akz
      ak1=dsqrt(al1)
      aq=adx*adx+ady*ady+adz*adz
      al3=aq+al1-2.*(adx*akx+ady*aky+adz*akz)
      qz=az*xi/ak1
      sz=1.-qz
      
      r=a
      x=r-xi*ak1
      qa=al3+r*r
      qab=aq+r*r-al1-2.*xi*r*ak1
      qb=qab-qa
      ucd=uc(sz)*cdexp(api*qz/(2.*xi))
	if(n.eq.1) goto 991
	if (n.eq.2) goto 992
	if (n.eq.3) goto 993
	if (n.eq.4) goto 994
	if (n.eq.5) goto 995
	if (n.eq.6)goto 996
      goto 989
      
c 1s
 991      us10=q1(qa,qz-1.,r)*q0(qab,-qz)
      us11=q0(qa,qz-1.)*q1(qab,-qz,x)
      us(1)=-(us10+us11)*aps*ucd
      goto 999

c 2s
 992     us20=q2(qa,qz-1.,r)*q0(qab,-qz)
      us21=q2(qab,-qz,x)*q0(qa,qz-1.)
      us22=2.*q1(qa,qz-1.,r)*q1(qab,-qz,x)
      us(2)=(us20+us21+us22)*aps*ucd

      goto 999
c 3s
 993     us30=q3(qa,qz-1.,r)*q0(qab,-qz)
      us31=q0(qa,qz-1.)*q3(qab,-qz,x)
      us32=3.*q2(qa,qz-1.,r)*q1(qab,-qz,x)
      us33=3.*q2(qab,-qz,x)*q1(qa,qz-1.,r)
      us(3)=-(us30+us31+us32+us33)*aps*ucd

      goto 999
c 4s
 994     us40=q4(qa,qz-1.,r)*q0(qab,-qz)
      us41=q4(qab,-qz,x)*q0(qa,qz-1.)
      us42=4.*q3(qa,qz-1.,r)*q1(qab,-qz,x)
      us43=4.*q3(qab,-qz,x)*q1(qa,qz-1.,r)
      us44=6.*q2(qa,qz-1.,r)*q2(qab,-qz,x)
      us(4)=(us40+us41+us42+us43+us44)*aps*ucd
     
      goto 999
c 5s
 995     us50=q5(qa,qz-1.,r)*q0(qab,-qz)
      us51=q5(qab,-qz,x)*q0(qa,qz-1.)
      us52=5.*q4(qa,qz-1.,r)*q1(qab,-qz,x)
      us53=5.*q4(qab,-qz,x)*q1(qa,qz-1.,r)
      us54=10.*q3(qa,qz-1.,r)*q2(qab,-qz,x)
      us55=10.*q3(qab,-qz,x)*q2(qa,qz-1.,r)
      us(5)=-(us50+us51+us52+us53+us54+us55)*aps*ucd
     
      goto 999
c 6s
 996     us60=q6(qa,qz-1.,r)*q0(qab,-qz)
      us61=q6(qab,-qz,x)*q0(qa,qz-1.)
      us62=6.*q5(qa,qz-1.,r)*q1(qab,-qz,x)
      us63=6.*q5(qab,-qz,x)*q1(qa,qz-1.,r)
      us64=15.*q4(qa,qz-1.,r)*q2(qab,-qz,x)
      us65=15.*q4(qab,-qz,x)*q2(qa,qz-1.,r)
      us66=20.*q3(qa,qz-1.,r)*q3(qab,-qz,x)
      us(6)=(us60+us61+us62+us63+us64+us65+us66)*aps*ucd

999	tcs=us(n)
989	end



      function tcp(a,az,adx,ady,adz,akx,aky,akz,n,c)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      dimension up(12)
c NON slater
      api=3.141592654d00
      xi=(0.0d00,1.0d00)
      

      al1=akx*akx+aky*aky+akz*akz
      ak1=dsqrt(al1)
      aq=adx*adx+ady*ady+adz*adz
      al3=aq+al1-2.*(adx*akx+ady*aky+adz*akz)
      qz=az*xi/ak1
      sz=1.-qz

      qz5=2.*xi*ak1
      r=a
      x=r-xi*ak1
      qa=al3+r*r
      qab=aq+r*r-al1-2.*xi*r*ak1
      qb=qab-qa
      ucd=uc(sz)*cdexp(api*qz/(2.*xi))
      
      aqkz=adz-akz
      q01x=akx+xi*aky
      qk1x=-adx-xi*ady+akx+xi*aky
      q01y=-akx+xi*aky
      qk1y=adx-xi*ady-akx+xi*aky
      akp2=aq-al3-al1

     
      if(c.eq.0.) then
      app=6.**.5/api
      va2=aqkz
      vb2=akz
      goto 272   
      endif  
      if(c.eq.1.) then 
      app=3.**.5/api
      va2=qk1x
      vb2=-q01x
      goto 272   
      endif  
      if(c.eq.(-1.)) then 
      app=3.**.5/api
      va2=qk1y
      vb2=-q01y
      goto 272   
      endif  

 272  continue
	if (n.eq.2) goto 292
	if (n.eq.3) goto 293
	if (n.eq.4) goto 294
	if (n.eq.5) goto 295
	if (n.eq.6) goto 296
	if (n.eq.7) goto 297
	if (n.eq.8) goto 298
	if (n.eq.9) goto 299
	if (n.eq.10) goto 2990
	if (n.eq.11) goto 2991
	if (n.eq.12) goto 2992
	goto 289
        
c 2p
 292     up20=q1(qa,qz-2.,r)*q0(qab,-qz-1.)
      up21=q1(qab,-qz-1.,x)*q0(qa,qz-2.)
      up22=(up20+up21)*tp0(qa,qb,qz,va2,vb2)
      up23=q0(qa,qz-2.)*q0(qab,-qz-1.)
      up24=up23*tp1(qz,va2,vb2,r,qz5)
      up(2)=-(up22+up24)*xi*app*ucd
      goto 290

c 3p
 293     up30=q2(qa,qz-2.,r)*q0(qab,-qz-1.)
      up31=q2(qab,-qz-1.,x)*q0(qa,qz-2.)
      up32=2.*q1(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up33=(up30+up31+up32)*tp0(qa,qb,qz,va2,vb2)
      up34=q1(qa,qz-2.,r)*q0(qab,-qz-1.)
      up35=q1(qab,-qz-1.,x)*q0(qa,qz-2.)
      up36=(up34+up35)*2.*tp1(qz,va2,vb2,r,qz5)
      up37=q0(qa,qz-2.)*q0(qab,-qz-1.)*tp2(qz,va2,vb2)
      up(3)=(up33+up36+up37)*app*xi*ucd
      goto 290

c 4p
 294     up40=q3(qa,qz-2.,r)*q0(qab,-qz-1.)
      up41=q3(qab,-qz-1.,x)*q0(qa,qz-2.)
      up42=3.*q2(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up43=3.*q2(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up44=(up40+up41+up42+up43)*tp0(qa,qb,qz,va2,vb2)
      up45=q2(qa,qz-2.,r)*q0(qab,-qz-1.)
      up46=q2(qab,-qz-1.,x)*q0(qa,qz-2.)
      up47=2.*q1(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up48=(up45+up46+up47)*3.*tp1(qz,va2,vb2,r,qz5)
      up490=q1(qa,qz-2.,r)*q0(qab,-qz-1.)
      up491=q1(qab,-qz-1.,x)*q0(qa,qz-2.)
      up49=(up490+up491)*3.*tp2(qz,va2,vb2)
      up(4)=-(up44+up48+up49)*xi*app*ucd
      goto 290

c 5p      
 295     up500=q4(qa,qz-2.,r)*q0(qab,-qz-1.)
      up501=q4(qab,-qz-1.,x)*q0(qa,qz-2.)
      up502=4.*q3(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up503=4.*q3(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up504=6.*q2(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up50=(up500+up501+up502+up503+up504)*tp0(qa,qb,qz,va2,vb2)
      up510=q3(qa,qz-2.,r)*q0(qab,-qz-1.)
      up511=q3(qab,-qz-1.,x)*q0(qa,qz-2.)
      up512=3.*q2(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up513=3.*q2(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up51=(up510+up511+up512+up513)*4.*tp1(qz,va2,vb2,r,qz5)
      up520=q2(qa,qz-2.,r)*q0(qab,-qz-1.)
      up521=q2(qab,-qz-1.,x)*q0(qa,qz-2.)
      up522=2.*q1(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up52=(up520+up521+up522)*6.*tp2(qz,va2,vb2)
      up(5)=(up50+up51+up52)*xi*app*ucd
      goto 290

c 6p
 296     up600=q5(qa,qz-2.,r)*q0(qab,-qz-1.)
      up601=q5(qab,-qz-1.,x)*q0(qa,qz-2.)
      up602=5.*q4(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up603=5.*q4(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up604=10.*q3(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up605=10.*q3(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up60=(up600+up601+up602+up603+up604+up605)*tp0(qa,qb,qz,va2,vb2)
      up610=q4(qa,qz-2.,r)*q0(qab,-qz-1.)
      up611=+q4(qab,-qz-1.,x)*q0(qa,qz-2.)
      up612=4.*q3(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up613=4.*q3(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up614=6.*q2(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up61=(up610+up611+up612+up613+up614)*5.*tp1(qz,va2,vb2,r,qz5)
      up620=q3(qa,qz-2.,r)*q0(qab,-qz-1.)
      up621=q3(qab,-qz-1.,x)*q0(qa,qz-2.)
      up622=3.*q2(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up623=3.*q2(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up62=(up620+up621+up622+up623)*10.*tp2(qz,va2,vb2)
      up(6)=-(up60+up61+up62)*xi*app*ucd
      goto 290
c 7p 
 297     up700=q6(qa,qz-2.,r)*q0(qab,-qz-1.)
      up701=q6(qab,-qz-1.,x)*q0(qa,qz-2.)
      up702=6.*q5(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up703=6.*q5(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up704=15.*q4(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up705=15.*q4(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up706=20.*q3(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up70=(up700+up701+up702+up703+up704+up705+up706)
     1     *tp0(qa,qb,qz,va2,vb2)
      up710=6.*q5(qa,qz-2.,r)*q0(qab,-qz-1.)
      up711=6.*q5(qab,-qz-1.,x)*q0(qa,qz-2.)
      up712=30.*q4(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up713=30.*q4(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up714=60.*q3(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up715=60.*q2(qa,qz-2.,r)*q3(qab,-qz-1.,x)
      up71=(up710+up711+up712+up713+up714+up715)
     1    *tp1(qz,va2,vb2,r,qz5)
      up720=15.*q4(qa,qz-2.,r)*q0(qab,-qz-1.)
      up721=15.*q4(qab,-qz-1.,x)*q0(qa,qz-2.)
      up722=60.*q3(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up723=60.*q3(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up724=90.*q2(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up72=(up720+up721+up722+up723+up724)*tp2(qz,va2,vb2)
      up(7)=(up70+up71+up72)*xi*app*ucd
      goto 290
c 8p 
 298     up800=q7(qa,qz-2.,r)*q0(qab,-qz-1.)
      up801=q7(qab,-qz-1.,x)*q0(qa,qz-2.)
      up802=7.*q6(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up803=7.*q6(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up804=21.*q5(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up805=21.*q5(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up806=35.*q4(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up807=35.*q3(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up80=(up800+up801+up802+up803+up804+up805+up806+up807)
     1     *tp0(qa,qb,qz,va2,vb2)
      up810=7.*q6(qa,qz-2.,r)*q0(qab,-qz-1.)
      up811=7.*q6(qab,-qz-1.,x)*q0(qa,qz-2.)
      up812=42.*q5(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up813=42.*q5(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up814=105.*q4(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up815=105.*q2(qa,qz-2.,r)*q4(qab,-qz-1.,x)
      up816=140.*q3(qa,qz-2.,r)*q3(qab,-qz-1.,x)
      up81=(up810+up811+up812+up813+up814+up815+up816)
     1    *tp1(qz,va2,vb2,r,qz5)
      up820=21.*q5(qa,qz-2.,r)*q0(qab,-qz-1.)
      up821=21.*q5(qab,-qz-1.,x)*q0(qa,qz-2.)
      up822=105.*q4(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up823=105.*q4(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up824=210.*q3(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up825=210.*q2(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up82=(up820+up821+up822+up823+up824+up825)*tp2(qz,va2,vb2)
      up(8)=-(up80+up81+up82)*xi*app*ucd
      goto 290
c 9p 
 299     up900=q8(qa,qz-2.,r)*q0(qab,-qz-1.)
      up901=q8(qab,-qz-1.,x)*q0(qa,qz-2.)
      up902=8.*q7(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up903=8.*q7(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up904=28.*q6(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up905=28.*q6(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up906=56.*q5(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up907=56.*q3(qab,-qz-1.,x)*q5(qa,qz-2.,r)
      up908=70.*q4(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up90=(up900+up901+up902+up903+up904+up905+up906+up907+up908)
     1     *tp0(qa,qb,qz,va2,vb2)
      up910=8.*q7(qa,qz-2.,r)*q0(qab,-qz-1.)
      up911=8.*q7(qab,-qz-1.,x)*q0(qa,qz-2.)
      up912=56.*q6(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up913=56.*q6(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up914=168.*q5(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up915=168.*q2(qa,qz-2.,r)*q5(qab,-qz-1.,x)
      up916=280.*q4(qa,qz-2.,r)*q3(qab,-qz-1.,x)
      up917=280.*q3(qa,qz-2.,r)*q4(qab,-qz-1.,x)
      up91=(up910+up911+up912+up913+up914+up915+up916+up917)
     1    *tp1(qz,va2,vb2,r,qz5)
      up920=28.*q6(qa,qz-2.,r)*q0(qab,-qz-1.)
      up921=28.*q6(qab,-qz-1.,x)*q0(qa,qz-2.)
      up922=168.*q5(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up923=168.*q5(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up924=420.*q4(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up925=420.*q2(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up926=560.*q3(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up92=(up920+up921+up922+up923+up924+up925+up926)
     1   *tp2(qz,va2,vb2)
      up(9)=(up90+up91+up92)*xi*app*ucd
      goto 290
c 10p 
 2990    up1000=q9(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1001=q9(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1002=9.*q8(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1003=9.*q8(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1004=36.*q7(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up1005=36.*q7(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up1006=84.*q6(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up1007=84.*q3(qab,-qz-1.,x)*q6(qa,qz-2.,r)
      up1008=126.*q5(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up1009=126.*q4(qab,-qz-1.,x)*q5(qa,qz-2.,r)
      up100=(up1000+up1001+up1002+up1003+up1004+up1005+up1006+up1007
     1 +up1008+up1009)*tp0(qa,qb,qz,va2,vb2)
      up1010=9.*q8(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1011=9.*q8(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1012=72.*q7(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1013=72.*q7(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1014=252.*q6(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up1015=252.*q2(qa,qz-2.,r)*q6(qab,-qz-1.,x)
      up1016=504.*q5(qa,qz-2.,r)*q3(qab,-qz-1.,x)
      up1017=504.*q3(qa,qz-2.,r)*q5(qab,-qz-1.,x)
      up1018=630.*q4(qa,qz-2.,r)*q4(qab,-qz-1.,x)
      up101=(up1010+up1011+up1012+up1013+up1014+up1015+up1016+up1017
     1  +up1018)*tp1(qz,va2,vb2,r,qz5)
      up1020=36.*q7(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1021=36.*q7(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1022=252.*q6(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1023=252.*q6(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1024=756.*q5(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up1025=756.*q2(qab,-qz-1.,x)*q5(qa,qz-2.,r)
      up1026=1260.*q4(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up1027=1260.*q3(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up102=(up1020+up1021+up1022+up1023+up1024+up1025+up1026+up1027)
     1   *tp2(qz,va2,vb2)
      up(10)=-(up100+up101+up102)*xi*app*ucd
      goto 290
c 11p 
 2991     up1100=q10(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1101=q10(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1102=10.*q9(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1103=10.*q9(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1104=45.*q8(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up1105=45.*q8(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up1106=120.*q7(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up1107=120.*q3(qab,-qz-1.,x)*q7(qa,qz-2.,r)
      up1108=210.*q6(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up1109=210.*q4(qab,-qz-1.,x)*q6(qa,qz-2.,r)
      up1110=252.*q5(qab,-qz-1.,x)*q5(qa,qz-2.,r)
      up110=(up1100+up1101+up1102+up1103+up1104+up1105+up1106+up1107
     1 +up1108+up1109+up1110)*tp0(qa,qb,qz,va2,vb2)
      up1120=10.*q9(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1121=10.*q9(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1122=90.*q8(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1123=90.*q8(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1124=360.*q7(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up1125=360.*q2(qa,qz-2.,r)*q7(qab,-qz-1.,x)
      up1126=840.*q6(qa,qz-2.,r)*q3(qab,-qz-1.,x)
      up1127=840.*q3(qa,qz-2.,r)*q6(qab,-qz-1.,x)
      up1128=1260.*q5(qa,qz-2.,r)*q4(qab,-qz-1.,x)
      up1129=1260.*q4(qa,qz-2.,r)*q5(qab,-qz-1.,x)
      up111=(up1120+up1121+up1122+up1123+up1124+up1125+up1126+up1127
     1  +up1128+up1129)*tp1(qz,va2,vb2,r,qz5)
      up1140=45.*q8(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1141=45.*q8(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1142=360.*q7(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1143=360.*q7(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1144=1260.*q6(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up1145=1260.*q2(qab,-qz-1.,x)*q6(qa,qz-2.,r)
      up1146=2520.*q5(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up1147=2520.*q3(qab,-qz-1.,x)*q5(qa,qz-2.,r)
      up1148=3150.*q4(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up112=(up1140+up1141+up1142+up1143+up1144+up1145+up1146+up1147
     1 +up1148)*tp2(qz,va2,vb2)
      up(11)=(up110+up111+up112)*xi*app*ucd
      goto 290
c 12p  
 2992      up1200=q11(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1201=q11(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1202=11.*q10(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1203=11.*q10(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1204=55.*q9(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up1205=55.*q9(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up1206=165.*q8(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up1207=165.*q3(qab,-qz-1.,x)*q8(qa,qz-2.,r)
      up1208=330.*q7(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up1209=330.*q4(qab,-qz-1.,x)*q7(qa,qz-2.,r)
      up1210=462.*q6(qab,-qz-1.,x)*q5(qa,qz-2.,r)
      up1211=462.*q5(qab,-qz-1.,x)*q6(qa,qz-2.,r)
      up120=(up1200+up1201+up1202+up1203+up1204+up1205+up1206+up1207
     1 +up1208+up1209+up1210+up1211)*tp0(qa,qb,qz,va2,vb2)
      up1220=11.*q10(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1221=11.*q10(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1222=110.*q9(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1223=110.*q9(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1224=495.*q8(qa,qz-2.,r)*q2(qab,-qz-1.,x)
      up1225=495.*q2(qa,qz-2.,r)*q8(qab,-qz-1.,x)
      up1226=1320.*q7(qa,qz-2.,r)*q3(qab,-qz-1.,x)
      up1227=1320.*q3(qa,qz-2.,r)*q7(qab,-qz-1.,x)
      up1228=2310.*q6(qa,qz-2.,r)*q4(qab,-qz-1.,x)
      up1229=2310.*q4(qa,qz-2.,r)*q6(qab,-qz-1.,x)
      up1230=2772.*q5(qa,qz-2.,r)*q5(qab,-qz-1.,x)
      up121=(up1220+up1221+up1222+up1223+up1224+up1225+up1226+up1227
     1  +up1228+up1229+up1230)*tp1(qz,va2,vb2,r,qz5)
      up1240=55.*q9(qa,qz-2.,r)*q0(qab,-qz-1.)
      up1241=55.*q9(qab,-qz-1.,x)*q0(qa,qz-2.)
      up1242=495.*q8(qa,qz-2.,r)*q1(qab,-qz-1.,x)
      up1243=495.*q8(qab,-qz-1.,x)*q1(qa,qz-2.,r)
      up1244=1980.*q7(qab,-qz-1.,x)*q2(qa,qz-2.,r)
      up1245=1980.*q2(qab,-qz-1.,x)*q7(qa,qz-2.,r)
      up1246=4620.*q6(qab,-qz-1.,x)*q3(qa,qz-2.,r)
      up1247=4620.*q3(qab,-qz-1.,x)*q6(qa,qz-2.,r)
      up1248=6930.*q5(qab,-qz-1.,x)*q4(qa,qz-2.,r)
      up1249=6930.*q4(qab,-qz-1.,x)*q5(qa,qz-2.,r)
      up122=(up1240+up1241+up1242+up1243+up1244+up1245+up1246+up1247
     1 +up1248+up1249)*tp2(qz,va2,vb2)
      up(12)=-(up120+up121+up122)*xi*app*ucd

 
 290     tcp=up(n)
 289     end





      function tcd(a,az,adx,ady,adz,akx,aky,akz,n,c)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      dimension ud(12)
c NON slater
      api=3.141592654d00
      xi=(0.0d00,1.0d00)
      

      al1=akx*akx+aky*aky+akz*akz
      ak1=dsqrt(al1)
      aq=adx*adx+ady*ady+adz*adz
      al3=aq+al1-2.*(adx*akx+ady*aky+adz*akz)
      qz=az*xi/ak1
      sz=1.-qz

      qz5=2.*xi*ak1
      r=a
      x=r-xi*ak1
      qa=al3+r*r
      qab=aq+r*r-al1-2.*xi*r*ak1
      qb=qab-qa
      ucd=uc(sz)*cdexp(api*qz/(2.*xi))
      
      aqkz=adz-akz
      q01x=akx+xi*aky
      qk1x=-adx-xi*ady+akx+xi*aky
      q01y=-akx+xi*aky
      qk1y=adx-xi*ady-akx+xi*aky
      akp2=aq-al3-al1
      qz03=qz*qz-3.*qz+2.

     

      if(c.eq.0.) then
      apd=10.**.5/api
      va3=3.*aqkz**2.-al3
      vb3=6.*aqkz*akz-akp2
      vc3=3.*akz**2.-al1
      goto 273   
      endif  
      if(c.eq.1.) then 
      apd=60.**.5/api
      va3=aqkz*qk1x
      vb3=-aqkz*q01x+akz*qk1x
      vc3=-akz*q01x
      goto 273   
      endif  
      if(c.eq.(-1.)) then 
      apd=60.**.5/api
      va3=aqkz*qk1y
      vb3=-aqkz*q01y+akz*qk1y
      vc3=-akz*q01y
      goto 273   
      endif  
      if(c.eq.2.) then 
      apd=15.**.5/api
      va3=qk1x*qk1x
      vb3=-2.*q01x*qk1x
      vc3=q01x*q01x
      goto 273   
      endif  
      if(c.eq.(-2.)) then 
      apd=15.**.5/api
      va3=qk1y*qk1y
      vb3=-2.*q01y*qk1y
      vc3=q01y*q01y
      goto 273   
      endif  


 
 273  zd1=2.*va3+2.*qz*vb3+vc3*qz*(qz+1.)
      zd2=(qz-1.)*(4.*va3+qz*vb3)
      zd3=qz03*va3

	if (n.eq.3) goto 393
	if (n.eq.4) goto 394
	if (n.eq.5) goto 395
	if (n.eq.6) goto 396
	if (n.eq.7) goto 397
	if (n.eq.8) goto 398
	if (n.eq.9) goto 399
	if (n.eq.10) goto 3990
	if (n.eq.11) goto 3991
	if (n.eq.12) goto 3992
	goto 389
	

c 3d
 393      ud30=q1(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud31=q1(qab,-qz-2.,x)*q0(qa,qz-3.)
      ud32=(ud30+ud31)*td0(qa,qb,zd1,zd2,zd3)
      ud33=q0(qa,qz-3.)*q0(qab,-qz-2.)
      ud34=ud33*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud(3)=(ud32+ud34)*apd*ucd

	goto 389
c 4d
 394      ud40=q2(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud41=q0(qa,qz-3.)*q2(qab,-qz-2.,x)
      ud42=2.*q1(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud43=(ud40+ud41+ud42)*td0(qa,qb,zd1,zd2,zd3)
      ud44=2.*q1(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud45=2.*q0(qa,qz-3.)*q1(qab,-qz-2.,x)
      ud46=(ud44+ud45)*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud47=q0(qa,qz-3.)*q0(qab,-qz-2.)
      ud48=ud47*td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud(4)=-(ud43+ud46+ud48)*apd*ucd

	goto 389
c 5d
 395      ud500=q3(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud501=q0(qa,qz-3.)*q3(qab,-qz-2.,x)
      ud502=3.*q2(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud503=3.*q1(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud50=(ud500+ud501+ud502+ud503)*td0(qa,qb,zd1,zd2,zd3)
      ud510=3.*q2(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud511=3.*q0(qa,qz-3.)*q2(qab,-qz-2.,x)
      ud512=6.*q1(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud51=(ud510+ud511+ud512)*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud520=3.*q1(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud521=3.*q0(qa,qz-3.)*q1(qab,-qz-2.,x)
      ud52=(ud520+ud521)*td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud530=q0(qa,qz-3.)*q0(qab,-qz-2.)
      ud53=ud530*td3(zd1,zd2,r,qz5)
      ud(5)=(ud50+ud51+ud52+ud53)*apd*ucd

	goto 389
c 6d 
 396     ud61=q4(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud61=ud61+q0(qa,qz-3.)*q4(qab,-qz-2.,x)
      ud61=ud61+4.*q3(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud61=ud61+4.*q1(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud61=ud61+6.*q2(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud61=ud61*td0(qa,qb,zd1,zd2,zd3)
      ud62=4.*q3(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud62=ud62+4.*q0(qa,qz-3.)*q3(qab,-qz-2.,x)
      ud62=ud62+12.*q2(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud62=ud62+12.*q1(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud62=ud62*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud63=6.*q2(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud63=ud63+6.*q0(qa,qz-3.)*q2(qab,-qz-2.,x)
      ud63=ud63+12.*q1(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud63=ud63*td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud64=4.*q1(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud64=ud64+4.*q0(qa,qz-3.)*q1(qab,-qz-2.,x)
      ud64=ud64*td3(zd1,zd2,r,qz5)
      ud65=q0(qa,qz-3.)*q0(qab,-qz-2.)
      ud65=ud65*td4(zd1)
      ud(6)=-(ud61+ud62+ud63+ud64+ud65)*apd*ucd

	goto 389
c 7d
 397     ud71=q5(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud71=ud71+q0(qa,qz-3.)*q5(qab,-qz-2.,x)
      ud71=ud71+5.*q4(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud71=ud71+5.*q1(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud71=ud71+10.*q3(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud71=ud71+10.*q2(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud71=ud71*td0(qa,qb,zd1,zd2,zd3)
      ud72=5.*q4(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud72=ud72+5.*q0(qa,qz-3.)*q4(qab,-qz-2.,x)
      ud72=ud72+20.*q3(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud72=ud72+20.*q1(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud72=ud72+30.*q2(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud72=ud72*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud73=10.*q3(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud73=ud73+10.*q0(qa,qz-3.)*q3(qab,-qz-2.,x)
      ud73=ud73+30.*q2(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud73=ud73+30.*q1(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud73=ud73*td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud74=10.*q2(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud74=ud74+10.*q0(qa,qz-3.)*q2(qab,-qz-2.,x)
      ud74=ud74+20.*q1(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud74=ud74*td3(zd1,zd2,r,qz5)
      ud75=5.*q1(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud75=ud75+5.*q0(qa,qz-3.)*q1(qab,-qz-2.,x) 
      ud75=ud75*td4(zd1)
      ud(7)=(ud71+ud72+ud73+ud74+ud75)*apd*ucd

	goto 389
c 8d
 398      ud81=q6(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud81=ud81+q0(qa,qz-3.)*q6(qab,-qz-2.,x)
      ud81=ud81+6.*q5(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud81=ud81+6.*q1(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud81=ud81+15.*q4(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud81=ud81+15.*q2(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud81=ud81+20.*q3(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud81=ud81*td0(qa,qb,zd1,zd2,zd3)
      ud82=6.*q5(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud82=ud82+6.*q0(qa,qz-3.)*q5(qab,-qz-2.,x)
      ud82=ud82+30.*q4(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud82=ud82+30.*q1(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud82=ud82+60.*q3(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud82=ud82+60.*q2(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud82=ud82*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud83=15.*q4(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud83=ud83+15.*q0(qa,qz-3.)*q4(qab,-qz-2.,x)
      ud83=ud83+60.*q3(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud83=ud83+60.*q1(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud83=ud83+90.*q2(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud83=ud83*td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud84=20.*q3(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud84=ud84+20.*q0(qa,qz-3.)*q3(qab,-qz-2.,x)
      ud84=ud84+60.*q2(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud84=ud84+60.*q1(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud84=ud84*td3(zd1,zd2,r,qz5)
      ud85=15.*q2(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud85=ud85+15.*q0(qa,qz-3.)*q2(qab,-qz-2.,x)
      ud85=ud85+30.*q1(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud85=ud85*td4(zd1)
      ud(8)=-(ud81+ud82+ud83+ud84+ud85)*apd*ucd

	goto 389
c 9d 
 399     ud91=q7(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud91=ud91+q0(qa,qz-3.)*q7(qab,-qz-2.,x)
      ud91=ud91+7.*q6(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud91=ud91+7.*q1(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud91=ud91+21.*q5(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud91=ud91+21.*q2(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud91=ud91+35.*q4(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud91=ud91+35.*q3(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud91=ud91*td0(qa,qb,zd1,zd2,zd3)
      ud92=7.*q6(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud92=ud92+7.*q0(qa,qz-3.)*q6(qab,-qz-2.,x)
      ud92=ud92+42.*q5(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud92=ud92+42.*q1(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud92=ud92+105.*q4(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud92=ud92+105.*q2(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud92=ud92+140.*q3(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud92=ud92*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud93=21.*q5(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud93=ud93+21.*q0(qa,qz-3.)*q5(qab,-qz-2.,x)
      ud93=ud93+105.*q4(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud93=ud93+105.*q1(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud93=ud93+210.*q3(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud93=ud93+210.*q2(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud93=ud93*td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud94=35.*q4(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud94=ud94+35.*q0(qa,qz-3.)*q4(qab,-qz-2.,x)
      ud94=ud94+140.*q3(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud94=ud94+140.*q1(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud94=ud94+210.*q2(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud94=ud94*td3(zd1,zd2,r,qz5)
      ud95=35.*q3(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud95=ud95+35.*q0(qa,qz-3.)*q3(qab,-qz-2.,x)
      ud95=ud95+105.*q2(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud95=ud95+105.*q1(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud95=ud95*td4(zd1)
      ud(9)=(ud91+ud92+ud93+ud94+ud95)*apd*ucd

	goto 389
c 10d 
 3990     ud1001=q8(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1002=q0(qa,qz-3.)*q8(qab,-qz-2.,x)
      ud1003=8.*q7(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1004=8.*q1(qa,qz-3.,r)*q7(qab,-qz-2.,x)
      ud1005=28.*q6(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1006=28.*q2(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1007=56.*q5(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1008=56.*q3(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1009=70.*q4(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud100=(ud1001+ud1002+ud1003+ud1004+ud1005+ud1006+ud1007+ud1008
     1 +ud1009)*td0(qa,qb,zd1,zd2,zd3)
      ud1010=8.*q7(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1011=8.*q0(qa,qz-3.)*q7(qab,-qz-2.,x)
      ud1012=56.*q6(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1013=56.*q1(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1014=168.*q5(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1015=168.*q2(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1016=280.*q4(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1017=280.*q3(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud101=(ud1010+ud1011+ud1012+ud1013+ud1014+ud1015+ud1016+ud1017)
     1  *td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud1020=28.*q6(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1021=28.*q0(qa,qz-3.)*q6(qab,-qz-2.,x)
      ud1022=168.*q5(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1023=168.*q1(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1024=420.*q4(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1025=420.*q2(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud1026=560.*q3(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud102=(ud1020+ud1021+ud1022+ud1023+ud1024+ud1025+ud1026)
     1  *td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud1030=56.*q5(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1031=56.*q0(qa,qz-3.)*q5(qab,-qz-2.,x)
      ud1032=280.*q4(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1033=280.*q1(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud1034=560.*q3(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1035=560.*q2(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud103=(ud1030+ud1031+ud1032+ud1033+ud1034+ud1035)
     1  *td3(zd1,zd2,r,qz5)
      ud1040=70.*q4(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1041=70.*q0(qa,qz-3.)*q4(qab,-qz-2.,x)
      ud1042=280.*q3(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1043=280.*q1(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1044=420.*q2(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud104=(ud1040+ud1041+ud1042+ud1043+ud1044)*td4(zd1)
      ud(10)=-(ud100+ud101+ud102+ud103+ud104)*apd*ucd

	goto 389
c 11d  
 3991      ud1101=q9(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1102=q0(qa,qz-3.)*q9(qab,-qz-2.,x)
      ud1103=9.*q8(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1104=9.*q1(qa,qz-3.,r)*q8(qab,-qz-2.,x)
      ud1105=36.*q7(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1106=36.*q2(qa,qz-3.,r)*q7(qab,-qz-2.,x)
      ud1107=84.*q6(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1108=84.*q3(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1109=126.*q5(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud1110=126.*q4(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud110=(ud1101+ud1102+ud1103+ud1104+ud1105+ud1106+ud1107+ud1108
     1 +ud1109+ud1110)*td0(qa,qb,zd1,zd2,zd3)
      ud1120=9.*q8(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1121=9.*q0(qa,qz-3.)*q8(qab,-qz-2.,x)
      ud1122=72.*q7(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1123=72.*q1(qa,qz-3.,r)*q7(qab,-qz-2.,x)
      ud1124=252.*q6(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1125=252.*q2(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1126=504.*q5(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1127=504.*q3(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1128=630.*q4(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud111=(ud1120+ud1121+ud1122+ud1123+ud1124+ud1125+ud1126+ud1127
     1 +ud1128)*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud1130=36.*q7(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1131=36.*q0(qa,qz-3.)*q7(qab,-qz-2.,x)
      ud1132=252.*q6(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1133=252.*q1(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1134=756.*q5(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1135=756.*q2(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1136=1260.*q4(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1137=1260.*q3(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud112=(ud1130+ud1131+ud1132+ud1133+ud1134+ud1135+ud1136+ud1137)
     1  *td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud1140=84.*q6(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1141=84.*q0(qa,qz-3.)*q6(qab,-qz-2.,x)
      ud1142=504.*q5(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1143=504.*q1(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1144=1260.*q4(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1145=1260.*q2(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud1146=1680.*q3(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud113=(ud1140+ud1141+ud1142+ud1143+ud1144+ud1145+ud1146)
     1  *td3(zd1,zd2,r,qz5)
      ud1150=126.*q5(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1151=126.*q0(qa,qz-3.)*q5(qab,-qz-2.,x)
      ud1152=630.*q4(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1153=630.*q1(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud1154=1260.*q3(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1155=1260.*q2(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud114=(ud1150+ud1151+ud1152+ud1153+ud1154+ud1155)*td4(zd1)
      ud(11)=(ud110+ud111+ud112+ud113+ud114)*apd*ucd
	goto 389

c 12d 
 3992     ud1201=q10(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1202=q0(qa,qz-3.)*q10(qab,-qz-2.,x)
      ud1203=10.*q9(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1204=10.*q1(qa,qz-3.,r)*q9(qab,-qz-2.,x)
      ud1205=45.*q8(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1206=45.*q2(qa,qz-3.,r)*q8(qab,-qz-2.,x)
      ud1207=120.*q7(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1208=120.*q3(qa,qz-3.,r)*q7(qab,-qz-2.,x)
      ud1209=210.*q6(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud1210=210.*q4(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1211=252.*q5(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud120=(ud1201+ud1202+ud1203+ud1204+ud1205+ud1206+ud1207+ud1208
     1 +ud1209+ud1210+ud1211)*td0(qa,qb,zd1,zd2,zd3)
      ud1220=10.*q9(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1221=10.*q0(qa,qz-3.)*q9(qab,-qz-2.,x)
      ud1222=90.*q8(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1223=90.*q1(qa,qz-3.,r)*q8(qab,-qz-2.,x)
      ud1224=360.*q7(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1225=360.*q2(qa,qz-3.,r)*q7(qab,-qz-2.,x)
      ud1226=840.*q6(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1227=840.*q3(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1228=1260.*q5(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud1229=1260.*q4(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud121=(ud1220+ud1221+ud1222+ud1223+ud1224+ud1225+ud1226+ud1227
     1 +ud1228+ud1229)*td1(qa,qb,zd1,zd2,zd3,r,qz5)
      ud1230=45.*q8(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1231=45.*q0(qa,qz-3.)*q8(qab,-qz-2.,x)
      ud1232=360.*q7(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1233=360.*q1(qa,qz-3.,r)*q7(qab,-qz-2.,x)
      ud1234=1260.*q6(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1235=1260.*q2(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1236=2520.*q5(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1237=2520.*q3(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1238=3150.*q4(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud122=(ud1230+ud1231+ud1232+ud1233+ud1234+ud1235+ud1236+ud1237
     1 +ud1238)*td2(qa,qb,zd1,zd2,zd3,r,qz5)
      ud1240=120.*q7(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1241=120.*q0(qa,qz-3.)*q7(qab,-qz-2.,x)
      ud1242=840.*q6(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1243=840.*q1(qa,qz-3.,r)*q6(qab,-qz-2.,x)
      ud1244=2520.*q5(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1245=2520.*q2(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1246=4200.*q4(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud1247=4200.*q3(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud123=(ud1240+ud1241+ud1242+ud1243+ud1244+ud1245+ud1246+ud1247)
     1  *td3(zd1,zd2,r,qz5)
      ud1250=210.*q6(qa,qz-3.,r)*q0(qab,-qz-2.)
      ud1251=210.*q0(qa,qz-3.)*q6(qab,-qz-2.,x)
      ud1252=1260.*q5(qa,qz-3.,r)*q1(qab,-qz-2.,x)
      ud1253=1260.*q1(qa,qz-3.,r)*q5(qab,-qz-2.,x)
      ud1254=3150.*q4(qa,qz-3.,r)*q2(qab,-qz-2.,x)
      ud1255=3150.*q2(qa,qz-3.,r)*q4(qab,-qz-2.,x)
      ud1256=4200.*q3(qa,qz-3.,r)*q3(qab,-qz-2.,x)
      ud124=(ud1250+ud1251+ud1252+ud1253+ud1254+ud1255+ud1256)
     1 *td4(zd1)
      ud(12)=-(ud120+ud121+ud122+ud123+ud124)*apd*ucd
 
 389     tcd=ud(n)
      end







      function tcf(a,az,adx,ady,adz,akx,aky,akz,n,c)
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      dimension uf(12)
c NON slater
      api=3.141592654d00
      xi=(0.0d00,1.0d00)
      

      al1=akx*akx+aky*aky+akz*akz
      ak1=dsqrt(al1)
      aq=adx*adx+ady*ady+adz*adz
      al3=aq+al1-2.*(adx*akx+ady*aky+adz*akz)
      qz=az*xi/ak1
      sz=1.-qz

      qz5=2.*xi*ak1
      r=a
      x=r-xi*ak1
      qa=al3+r*r
      qab=aq+r*r-al1-2.*xi*r*ak1
      qb=qab-qa
      ucd=uc(sz)*cdexp(api*qz/(2.*xi))
      
      aqkz=adz-akz
      q01x=akx+xi*aky
      qk1x=-adx-xi*ady+akx+xi*aky
      q01y=-akx+xi*aky
      qk1y=adx-xi*ady-akx+xi*aky
      akp2=aq-al3-al1
      qz03=qz*qz-3.*qz+2.
      qz04=qz*qz*qz-6.*qz*qz+11.*qz-6.
     

      if(c.eq.0.) then
      apf=56.**.5/api
      va4=akz*(5.*akz*akz-3.*al1)
      vb4=15.*aqkz*akz*akz-3.*aqkz*al1-3.*akz*akp2
      vc4=15.*aqkz**2.*akz-3.*al3*akz-3.*aqkz*akp2
      vd4=aqkz*(5.*aqkz**2.-3.*al3)
      goto 274   
      endif  
      if(c.eq.1.) then 
      apf=42.**.5/api
      va4=q01x*(al1-5.*akz*akz)
      vb4=-qk1x*(al1-5.*akz*akz)+q01x*(aq-al3-al1-10.*aqkz*akz)
      vc4=-qk1x*(akp2-10.*aqkz*akz)+q01x*(al3-5.*aqkz*aqkz)
      vd4=-qk1x*(al3-5.*aqkz*aqkz)
      goto 274   
      endif  
      if(c.eq.(-1.)) then 
      apf=42.**.5/api
      va4=q01y*(al1-5.*akz*akz)
      vb4=-qk1y*(al1-5.*akz*akz)+q01y*(akp2-10.*aqkz*akz)
      vc4=-qk1y*(akp2-10.*aqkz*akz)+q01y*(al3-5.*aqkz**2.)
      vd4=-qk1y*(al3-5.*aqkz**2.)
      goto 274   
      endif  
      if(c.eq.2.) then 
      apf=420.**.5/api
      va4=akz*q01x*q01x
      vb4=-2.*akz*qk1x*q01x+aqkz*q01x*q01x
      vc4=-2.*aqkz*qk1x*q01x+akz*qk1x*qk1x
      vd4=aqkz*qk1x*qk1x
      goto 274   
      endif  
      if(c.eq.(-2.)) then 
      apf=420.**.5/api
      va4=akz*q01y*q01y
      vb4=-2.*akz*qk1y*q01y+aqkz*q01y*q01y
      vc4=-2.*aqkz*qk1y*q01y+akz*qk1y*qk1y
      vd4=aqkz*qk1y*qk1y
      goto 274   
      endif  
      if(c.eq.3.) then 
      apf=70.**.5/api
      va4=-q01x*q01x*q01x
      vb4=3.*q01x*q01x*qk1x
      vc4=-3.*q01x*qk1x*qk1x
      vd4=qk1x*qk1x*qk1x
      goto 274   
      endif  
      if(c.eq.(-3.)) then 
      apf=70.**.5/api
      va4=-q01y*q01y*q01y
      vb4=3.*q01y*q01y*qk1y
      vc4=-3.*q01y*qk1y*qk1y
      vd4=qk1y*qk1y*qk1y
      goto 274   
      endif  


c  4f � 12f
    
 274  zf1=qz*(va4*(qz+1.)*(qz+2.)+3.*vb4*(qz+1.)+6.*vc4)
     1 +6.*vd4
      zf2=(vb4*qz*(qz+1.)+6.*vc4*qz+18.*vd4)*(qz-1.)
      zf3=qz03*(vc4*qz+9.*vd4)
      zf4=vd4*qz04

	if (n.eq.4) goto 484
	if (n.eq.5) goto 485
	if (n.eq.6) goto 486
	if (n.eq.7) goto 487
	if (n.eq.8) goto 488
	if (n.eq.9) goto 489
	if (n.eq.10) goto 490
	if (n.eq.11) goto 491
	if (n.eq.12) goto 492
	goto 440
c 4f
 484     uf40=q1(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf41=q1(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf42=(uf40+uf41)*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf43=q0(qa,qz-4.)*q0(qab,-qz-3.)
      uf44=uf43*tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf(4)=(uf42+uf44)*xi*apf*ucd
	goto 440

c 5f
 485     uf50=q2(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf51=q2(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf52=2.*q1(qab,-qz-3.,x)*q1(qa,qz-4.,r)
      uf53=(uf50+uf51+uf52)*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf54=q1(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf55=q0(qa,qz-4.)*q1(qab,-qz-3.,x)
      uf56=(uf54+uf55)*2.*tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf57=q0(qa,qz-4.)*q0(qab,-qz-3.)
      uf58=uf57*tf2(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf(5)=-(uf53+uf56+uf58)*xi*apf*ucd

	goto 440
c 6f
486      uf61=q3(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf61=uf61+q3(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf61=uf61+3.*q2(qab,-qz-3.,x)*q1(qa,qz-4.,r)
      uf61=uf61+3.*q1(qab,-qz-3.,x)*q2(qa,qz-4.,r)
      uf61=uf61*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf62=q2(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf62=uf62+q0(qa,qz-4.)*q2(qab,-qz-3.,x)
      uf62=uf62+2.*q1(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf62=uf62*3.*tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf63=q1(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf63=uf63+q0(qa,qz-4.)*q1(qab,-qz-3.,x)
      uf63=uf63*3.*tf2(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf64=q0(qa,qz-4.)*q0(qab,-qz-3.)
      uf64=uf64*tf3(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf(6)=(uf61+uf62+uf63+uf64)*xi*apf*ucd

	goto 440
c 7f
487      uf71=q4(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf71=uf71+q4(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf71=uf71+4.*q3(qab,-qz-3.,x)*q1(qa,qz-4.,r)
      uf71=uf71+4.*q1(qab,-qz-3.,x)*q3(qa,qz-4.,r)
      uf71=uf71+6.*q2(qab,-qz-3.,x)*q2(qa,qz-4.,r)
      uf71=uf71*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf72=q3(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf72=uf72+q0(qa,qz-4.)*q3(qab,-qz-3.,x)
      uf72=uf72+3.*q2(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf72=uf72+3.*q1(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf72=uf72*4.*tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf73=q2(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf73=uf73+q0(qa,qz-4.)*q2(qab,-qz-3.,x)
      uf73=uf73+2.*q1(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf73=uf73*6.*tf2(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf74=q1(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf74=uf74+q0(qa,qz-4.)*q1(qab,-qz-3.,x)
      uf74=uf74*4.*tf3(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf75=q0(qa,qz-4.)*q0(qab,-qz-3.)
      uf75=uf75*tf4(qa,qb,zf1,zf2,zf3,r,qz5)
      uf(7)=-(uf71+uf72+uf73+uf74+uf75)*xi*apf*ucd

	goto 440
c 8f
488      uf81=q5(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf81=uf81+q5(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf81=uf81+5.*q4(qab,-qz-3.,x)*q1(qa,qz-4.,r)
      uf81=uf81+5.*q1(qab,-qz-3.,x)*q4(qa,qz-4.,r)
      uf81=uf81+10.*q3(qab,-qz-3.,x)*q2(qa,qz-4.,r)
      uf81=uf81+10.*q2(qab,-qz-3.,x)*q3(qa,qz-4.,r)
      uf81=uf81*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf82=5.*q4(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf82=uf82+5.*q0(qa,qz-4.)*q4(qab,-qz-3.,x)
      uf82=uf82+20.*q3(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf82=uf82+20.*q1(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf82=uf82+30.*q2(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf82=uf82*tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf83=10.*q3(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf83=uf83+10.*q0(qa,qz-4.)*q3(qab,-qz-3.,x)
      uf83=uf83+30.*q2(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf83=uf83+30.*q1(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf83=uf83*tf2(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf84=10.*q2(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf84=uf84+10.*q0(qa,qz-4.)*q2(qab,-qz-3.,x)
      uf84=uf84+20.*q1(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf84=uf84*tf3(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf85=5.*q1(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf85=uf85+5.*q0(qa,qz-4.)*q1(qab,-qz-3.,x)
      uf85=uf85*tf4(qa,qb,zf1,zf2,zf3,r,qz5)
      uf86=q0(qa,qz-4.)*q0(qab,-qz-3.)
      uf86=uf86*tf5(zf1,zf2,r,qz5)
      uf(8)=(uf81+uf82+uf83+uf84+uf85+uf86)*xi*apf*ucd

	goto 440
c 9f  
489      uf91=q6(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf91=uf91+q6(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf91=uf91+6.*q5(qab,-qz-3.,x)*q1(qa,qz-4.,r)
      uf91=uf91+6.*q1(qab,-qz-3.,x)*q5(qa,qz-4.,r)
      uf91=uf91+15.*q4(qab,-qz-3.,x)*q2(qa,qz-4.,r)
      uf91=uf91+15.*q2(qab,-qz-3.,x)*q4(qa,qz-4.,r)
      uf91=uf91+20.*q3(qab,-qz-3.,x)*q3(qa,qz-4.,r)
      uf91=uf91*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf92=6.*q5(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf92=uf92+6.*q0(qa,qz-4.)*q5(qab,-qz-3.,x)
      uf92=uf92+30.*q4(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf92=uf92+30.*q1(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf92=uf92+60.*q3(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf92=uf92+60.*q2(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf92=uf92*tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf93=15.*q4(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf93=uf93+15.*q0(qa,qz-4.)*q4(qab,-qz-3.,x)
      uf93=uf93+60.*q3(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf93=uf93+60.*q1(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf93=uf93+90.*q2(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf93=uf93*tf2(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf94=20.*q3(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf94=uf94+20.*q0(qa,qz-4.)*q3(qab,-qz-3.,x)
      uf94=uf94+60.*q2(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf94=uf94+60.*q1(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf94=uf94*tf3(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf95=15.*q2(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf95=uf95+15.*q0(qa,qz-4.)*q2(qab,-qz-3.,x)
      uf95=uf95+30.*q1(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf95=uf95*tf4(qa,qb,zf1,zf2,zf3,r,qz5)
      uf96=6.*q1(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf96=uf96+6.*q0(qa,qz-4.)*q1(qab,-qz-3.,x)
      uf96=uf96*tf5(zf1,zf2,r,qz5)
      uf97=q0(qa,qz-4.)*q0(qab,-qz-3.)
      uf97=uf97*tf6(zf1)
      uf(9)=-(uf91+uf92+uf93+uf94+uf95+uf96+uf97)*xi*apf*ucd
      
	goto 440
c 10f  
490      uf101=q7(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf101=uf101+q7(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf101=uf101+7.*q6(qab,-qz-3.,x)*q1(qa,qz-4.,r)
      uf101=uf101+7.*q1(qab,-qz-3.,x)*q6(qa,qz-4.,r)
      uf101=uf101+21.*q5(qab,-qz-3.,x)*q2(qa,qz-4.,r)
      uf101=uf101+21.*q2(qab,-qz-3.,x)*q5(qa,qz-4.,r)
      uf101=uf101+35.*q4(qab,-qz-3.,x)*q3(qa,qz-4.,r)
      uf101=uf101+35.*q3(qab,-qz-3.,x)*q4(qa,qz-4.,r)
      uf101=uf101*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf102=7.*q6(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf102=uf102+7.*q0(qa,qz-4.)*q6(qab,-qz-3.,x)
      uf102=uf102+42.*q5(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf102=uf102+42.*q1(qa,qz-4.,r)*q5(qab,-qz-3.,x)
      uf102=uf102+105.*q4(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf102=uf102+105.*q2(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf102=uf102+140.*q3(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf102=uf102*tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf103=21.*q5(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf103=uf103+21.*q0(qa,qz-4.)*q5(qab,-qz-3.,x)
      uf103=uf103+105.*q4(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf103=uf103+105.*q1(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf103=uf103+210.*q3(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf103=uf103+210.*q2(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf103=uf103*tf2(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf104=35.*q4(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf104=uf104+35.*q0(qa,qz-4.)*q4(qab,-qz-3.,x)
      uf104=uf104+140.*q3(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf104=uf104+140.*q1(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf104=uf104+210.*q2(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf104=uf104*tf3(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf105=35.*q3(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf105=uf105+35.*q0(qa,qz-4.)*q3(qab,-qz-3.,x)
      uf105=uf105+105.*q2(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf105=uf105+105.*q1(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf105=uf105*tf4(qa,qb,zf1,zf2,zf3,r,qz5)
      uf106=21.*q2(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf106=uf106+21.*q0(qa,qz-4.)*q2(qab,-qz-3.,x)
      uf106=uf106+42.*q1(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf106=uf106*tf5(zf1,zf2,r,qz5)
      uf107=7.*q1(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf107=uf107+7.*q0(qa,qz-4.)*q1(qab,-qz-3.,x)
      uf107=uf107*tf6(zf1)
      uf(10)=(uf101+uf102+uf103+uf104+uf105+uf106+uf107)*
     1         xi*apf*ucd

	goto 440
c 11f   
491      uf1101=q8(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1102=q8(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf1103=8.*q7(qab,-qz-3.,x)*q1(qa,qz-4.,r)
      uf1104=8.*q1(qab,-qz-3.,x)*q7(qa,qz-4.,r)
      uf1105=28.*q6(qab,-qz-3.,x)*q2(qa,qz-4.,r)
      uf1106=28.*q2(qab,-qz-3.,x)*q6(qa,qz-4.,r)
      uf1107=56.*q5(qab,-qz-3.,x)*q3(qa,qz-4.,r)
      uf1108=56.*q3(qab,-qz-3.,x)*q5(qa,qz-4.,r)
      uf1109=70.*q4(qab,-qz-3.,x)*q4(qa,qz-4.,r)
      uf110=(uf1101+uf1102+uf1103+uf1104+uf1105+uf1106+uf1107+uf1108
     1 +uf1109)*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf1120=8.*q7(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1121=8.*q0(qa,qz-4.)*q7(qab,-qz-3.,x)
      uf1122=56.*q6(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1123=56.*q1(qa,qz-4.,r)*q6(qab,-qz-3.,x)
      uf1124=168.*q5(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf1125=168.*q2(qa,qz-4.,r)*q5(qab,-qz-3.,x)
      uf1126=280.*q4(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf1127=280.*q3(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf111=(uf1120+uf1121+uf1122+uf1123+uf1124+uf1125+uf1126+uf1127)
     1  *tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf1130=28.*q6(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1131=28.*q0(qa,qz-4.)*q6(qab,-qz-3.,x)
      uf1132=168.*q5(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1133=168.*q1(qa,qz-4.,r)*q5(qab,-qz-3.,x)
      uf1134=420.*q4(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf1135=420.*q2(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf1136=560.*q3(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf112=(uf1130+uf1131+uf1132+uf1133+uf1134+uf1135+uf1136)
     1  *tf2(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf1140=56.*q5(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1141=56.*q0(qa,qz-4.)*q5(qab,-qz-3.,x)
      uf1142=280.*q4(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1143=280.*q1(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf1144=560.*q3(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf1145=560.*q2(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf113=(uf1140+uf1141+uf1142+uf1143+uf1144+uf1145)
     1  *tf3(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf1150=70.*q4(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1151=70.*q0(qa,qz-4.)*q4(qab,-qz-3.,x)
      uf1152=280.*q3(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1153=280.*q1(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf1154=420.*q2(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf114=(uf1150+uf1151+uf1152+uf1153+uf1154)
     1 *tf4(qa,qb,zf1,zf2,zf3,r,qz5)
      uf1160=56.*q3(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1161=56.*q0(qa,qz-4.)*q3(qab,-qz-3.,x)
      uf1162=168.*q2(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1163=168.*q1(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf115=(uf1160+uf1161+uf1162+uf1163)*tf5(zf1,zf2,r,qz5)
      uf1170=28.*q2(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1171=28.*q0(qa,qz-4.)*q2(qab,-qz-3.,x)
      uf1172=56.*q1(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf116=(uf1170+uf1171+uf1172)*tf6(zf1)
      uf(11)=-(uf110+uf111+uf112+uf113+uf114+uf115+uf116)*
     1         xi*apf*ucd

	goto 440
c 12f  
492      uf1201=q9(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1202=q9(qab,-qz-3.,x)*q0(qa,qz-4.)
      uf1203=9.*q8(qab,-qz-3.,x)*q1(qa,qz-4.,r)
      uf1204=9.*q1(qab,-qz-3.,x)*q8(qa,qz-4.,r)
      uf1205=36.*q7(qab,-qz-3.,x)*q2(qa,qz-4.,r)
      uf1206=36.*q2(qab,-qz-3.,x)*q7(qa,qz-4.,r)
      uf1207=84.*q6(qab,-qz-3.,x)*q3(qa,qz-4.,r)
      uf1208=84.*q3(qab,-qz-3.,x)*q6(qa,qz-4.,r)
      uf1209=126.*q5(qab,-qz-3.,x)*q4(qa,qz-4.,r)
      uf1210=126.*q4(qab,-qz-3.,x)*q5(qa,qz-4.,r)
      uf120=(uf1201+uf1202+uf1203+uf1204+uf1205+uf1206+uf1207+uf1208
     1 +uf1209+uf1210)*tf0(qa,qb,zf1,zf2,zf3,zf4)
      uf1220=9.*q8(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1221=9.*q0(qa,qz-4.)*q8(qab,-qz-3.,x)
      uf1222=72.*q7(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1223=72.*q1(qa,qz-4.,r)*q7(qab,-qz-3.,x)
      uf1224=252.*q6(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf1225=252.*q2(qa,qz-4.,r)*q6(qab,-qz-3.,x)
      uf1226=504.*q5(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf1227=504.*q3(qa,qz-4.,r)*q5(qab,-qz-3.,x)
      uf1228=630.*q4(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf121=(uf1220+uf1221+uf1222+uf1223+uf1224+uf1225+uf1226+uf1227
     1 +uf1228)*tf1(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf1230=36.*q7(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1231=36.*q0(qa,qz-4.)*q7(qab,-qz-3.,x)
      uf1232=252.*q6(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1233=252.*q1(qa,qz-4.,r)*q6(qab,-qz-3.,x)
      uf1234=756.*q5(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf1235=756.*q2(qa,qz-4.,r)*q5(qab,-qz-3.,x)
      uf1236=1260.*q4(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf1237=1260.*q3(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf122=(uf1230+uf1231+uf1232+uf1233+uf1234+uf1235+uf1236+uf1237)
     1  *tf2(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf1240=84.*q6(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1241=84.*q0(qa,qz-4.)*q6(qab,-qz-3.,x)
      uf1242=504.*q5(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1243=504.*q1(qa,qz-4.,r)*q5(qab,-qz-3.,x)
      uf1244=1260.*q4(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf1245=1260.*q2(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf1246=1680.*q3(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf123=(uf1240+uf1241+uf1242+uf1243+uf1244+uf1245+uf1246)
     1  *tf3(qa,qb,zf1,zf2,zf3,zf4,r,qz5)
      uf1250=126.*q5(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1251=126.*q0(qa,qz-4.)*q5(qab,-qz-3.,x)
      uf1252=630.*q4(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1253=630.*q1(qa,qz-4.,r)*q4(qab,-qz-3.,x)
      uf1254=1260.*q3(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf1255=1260.*q2(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf124=(uf1250+uf1251+uf1252+uf1253+uf1254+uf1255)
     1 *tf4(qa,qb,zf1,zf2,zf3,r,qz5)
      uf1260=126.*q4(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1261=126.*q0(qa,qz-4.)*q4(qab,-qz-3.,x)
      uf1262=504.*q3(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1263=504.*q1(qa,qz-4.,r)*q3(qab,-qz-3.,x)
      uf1264=756.*q2(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf125=(uf1260+uf1261+uf1262+uf1263+uf1264)
     1  *tf5(zf1,zf2,r,qz5)
      uf1270=84.*q3(qa,qz-4.,r)*q0(qab,-qz-3.)
      uf1271=84.*q0(qa,qz-4.)*q3(qab,-qz-3.,x)
      uf1272=252.*q2(qa,qz-4.,r)*q1(qab,-qz-3.,x)
      uf1273=252.*q1(qa,qz-4.,r)*q2(qab,-qz-3.,x)
      uf126=(uf1270+uf1271+uf1272+uf1273)*tf6(zf1)
      uf(12)=(uf120+uf121+uf122+uf123+uf124+uf125+uf126)*
     1         xi*apf*ucd

  
 440      tcf=uf(n)
      end
	
      SUBROUTINE GAULEG(X1,X2,X,W,N,EPS)
C . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
C .                                                                   .
C .   P R O G R A M                                                   .
C .                  TO CALCULATE THE NODES AND WEIGHTS OF THE        .
C .                  GAUSS-LEGENDRE QUADRATURE. PUBLISHED IN:         .
C .                  W.H. PRESS, B.F. FLANERY, S.A. TEUKOLSKY,        .
C .                  AND W.T.VETTERLEY, NUMERICAL RECIPES: THE        .
C .                  ART OF SCIENTIFIC COMPUTING (CAMBRIDGE           .
C .                  UNIVERSITY PRESS, CAMBRIDGE, 1986), CHAP. 4      .
C .                                                                   .
C . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .
      IMPLICIT REAL*8 (A-H,O-Z)
      DIMENSION X(N),W(N)
      DATA DZERO/0.D0/, QUAT/0.25D0/, HALF/0.5D0/, ONE/1.D0/, TWO/2.D0/
      PI = DACOS(-ONE)
      M=(N+1)/2
      XM=HALF*(X2+X1)
      XL=HALF*(X2-X1)
      DO 12 I = 1 , M
        Z=DCOS(PI*(I-QUAT)/(N+HALF))
    1   CONTINUE
          P1=ONE
          P2=DZERO
          DO 11 J = 1 , N
            P3=P2
            P2=P1
            P1=((TWO*J-ONE)*Z*P2-(J-ONE)*P3)/J
   11     CONTINUE
          PP=N*(Z*P1-P2)/(Z*Z-ONE)
          Z1=Z
          Z=Z1-P1/PP
        IF (ABS(Z-Z1).GT.EPS) GO TO 1
        X(I)=XM-XL*Z
        X(N+1-I)=XM+XL*Z
        W(I)=TWO*XL/((ONE-Z*Z)*PP*PP)
        W(N+1-I)=W(I)
   12 CONTINUE
      RETURN				
      END
C
      SUBROUTINE GAULAG(X,W,N,ALF)
      INTEGER N,MAXIT
      DOUBLE PRECISION ALF,W(N),X(N)
      DOUBLE PRECISION EPS
      PARAMETER (EPS=3.D-14,MAXIT=10)
CU    USES GAMMLN
      INTEGER I,ITS,J
      DOUBLE PRECISION AI,GAMMLN
      DOUBLE PRECISION P1,P2,P3,PP,Z,Z1
      DO 13 I=1,N
        IF(I.EQ.1)THEN
          Z=(1.D0+ALF)*(3.D0+.92D0*ALF)/(1.D0+2.4D0*N+1.8D0*ALF)
        ELSE IF(I.EQ.2)THEN
          Z=Z+(15.D0+6.25D0*ALF)/(1.D0+.9D0*ALF+2.5D0*N)
        ELSE
          AI=I-2
          Z=Z+((1.D0+2.55D0*AI)/(1.9D0*AI)+1.26D0*AI*ALF/(1.D0+3.5D0*AI)
     *)*
     *(Z-X(I-2))/(1.D0+.3D0*ALF)
        ENDIF
        DO 12 ITS=1,MAXIT
          P1=1.D0
          P2=0.D0
          DO 11 J=1,N
            P3=P2
            P2=P1
            P1=((2*J-1+ALF-Z)*P2-(J-1+ALF)*P3)/J
11        CONTINUE
          PP=(N*P1-(N+ALF)*P2)/Z
          Z1=Z
          Z=Z1-P1/PP
          IF(ABS(Z-Z1).LE.EPS)GOTO 1
12      CONTINUE
        PAUSE 'TOO MANY ITERATIONS IN GAULAG'
1       X(I)=Z
        W(I)=-EXP(GAMMLN(ALF+N)-GAMMLN( DBLE(N)))/(PP*N*P2)
13    CONTINUE
      RETURN
      END
C
      FUNCTION GAMMLN(XX)
      REAL*8 COF(6),STP,HALF,ONE,FPF,X,TMP,SER,XX,GAMMLN
      DATA COF,STP/76.18009173D0,-86.50532033D0,24.01409822D0,
     *    -1.231739516D0,.120858003D-2,-.536382D-5,2.50662827465D0/
      DATA HALF,ONE,FPF/0.5D0,1.0D0,5.5D0/
      X=XX-ONE
      TMP=X+FPF
      TMP=(X+HALF)*LOG(TMP)-TMP
      SER=ONE
      DO 11 J=1,6
        X=X+ONE
        SER=SER+COF(J)/X
11    CONTINUE
      GAMMLN=TMP+LOG(STP*SER)
      RETURN
      END
C-------------------------------------
C .............................................................................................................................................
	Subroutine S2qff(d,azwc,nleg,akx,aky,akz,ucd,qff)
C ..              SUBROUTINE POUR CALCULER LA FONCTION D'ONDE COULOMBIENNE			..
	implicit doubleprecision (a-h)
	implicit complex*16 (o-z)
	Dimension dx(nleg),aw(nleg),qff(nleg,nleg,nleg),azwc(nleg)
	call GAULEG(-1.d0,1.d0,dx,aw,nleg,2d-16)

	api=dacos(-1.d0)
	xi=(0.0d0,1.0d0)
	ak=dsqrt(akx*akx+aky*aky+akz*akz)
C ..           Constant 


C ..
C ..				  L'integrale
C ..
	do i=1,nleg
	do j=1,nleg
	do k=1,nleg
	
	ar=(d/2.d0)*(dx(i)+1.d0)
	et=(api/2.d0)*(dx(j)+1.d0)
	ef=api*(dx(k)+1.d0)
C  ..
C  .. Les Arguments de r (rx,ry,rz)
C  ..
	arx=ar*dsin(et)*dcos(ef)
	ary=ar*dsin(et)*dsin(ef)
	arz=ar*dcos(et)
C ..
C .. symbole akr ===> ke.r (Vecteur)
C ..  			    adr ===> k.r  (Vecteur)
C ..                  amkr ===> ke.r
C .. 
	akr=akx*arx+aky*ary+akz*arz
c	adr=adx*arx+ady*ary+adz*arz
	amkr=ak*ar
C ..
C ..           La charge 
C ..
	b1=1./ak
	b2=azwc(i)/ak

C ..     LES ARGUMENTS DE UC	
	tz2=1.d0+xi*b2
C ..     LES ARGUMENTS DE UF1
C ..
C ..           ze1,zz,zi ===> les arguments de UF1 pour Phi(Z=1), b1=Z/k
C ..           ze2,zz,zi===> les arguments de UF1 pour Phi(Z=variable), b2=Z(variable)/k
C ..
	ze1=-xi*b1
	ze2=-xi*b2
	zz=1.d00+xi*0.d00
 	zi=-xi*(akr+amkr)
C ..
C .. Les Fonctions d'onde Col pour z=1 et z variable
C ..                      Phic1==> fonction d'onde colombienne pour z=1
C ..                      Phic2==> fonction d'onde colombienne pour z=variable
C ..
	phic1=cdexp(xi*akr)*uf1(ze1,zz,zi)
	phic2=cdexp(xi*akr)*dexp(api*b2/2.d0)*uc(tz2)*uf1(ze2,zz,zi)
	phic=phic2/ucd-phic1
	qff(i,j,k)=phic
	enddo
	enddo
	enddo
	return
	end
C ..................................................................................

C ..
C .. LA FONCTION D'ONDE COLOMBIENNE AVEC UNE CHARGE VARIABLE POUR NEON 2S
C ..
	Function TCN2S(qff,fr,adx,ady,adz,d,nleg)
	implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
	dimension aw(500),dx(500),fr(nleg),qff(nleg,nleg,nleg)

      call GAULEG(-1.d0,1.d0,dx,aw,nleg,2d-16)            


      api=dacos(-1.d0)
	xi=(0.d0,1.d0)
	xii=(0.d0,-1.d0)
C. L'intervale de r

C. L'intervale de Theta
	eti=0.d0
	etf=api
C. L'intervale de Phi
	hii=0.d0
	hif=2*api

	qs=(0.d0,0.d0)
	do i=1,nleg
	do j=1,nleg
	do k=1,nleg

	ar=(d/2.d0)*(dx(i)+1.d0)
	et=(etf/2.d0)*(dx(j)+1.d0)
	hi=(hif/2.d0)*(dx(k)+1.d0)
C ..
C ..               arx,ary,arz Les composantes de vecteur r
C ..
	arx=ar*dcos(hi)*dsin(et)
	ary=ar*dsin(hi)*dsin(et)
	arz=ar*dcos(et)

c	ak=dsqrt(akx*akx+aky*aky+akz*akz)
C ..
C .. symbole 
C ..  			    adr === k.r  (Vecteur)
C .. 
	adr=adx*arx+ady*ary+adz*arz
	his=fr(i)

C ..
C ..            ax,ay ==> cos(theta), phi respectivement
C ..			  qylm ==> Les harmoniques Spheriques
C ..
	ax=dcos(et)
	ay=hi
	qylm= ylm(0,0.d0,ax,ay)


	tf=dconjg(qff(i,j,k))*his*cdexp(xi*adr)*qylm
C  .. L'INTEGRALE
	qs=qs+aw(i)*aw(j)*aw(k)*dsin(et)*ar*ar*(d/2.d0)*
     $(etf/2.d0)*(hif/2.d0)*tf	 
	enddo
	enddo
	enddo
	tcn2s=qs/dsqrt((2.d0*api)**3)

	end
C  .. 
C  .. Pour le cas de 1/r0 ou 1/r01
C  ..
	Function TCN2S0(qff,fr,adx,ady,adz,d,nleg)
	implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
	dimension aw(500),dx(500),fr(nleg),qff(nleg,nleg,nleg)

      call GAULEG(-1.d0,1.d0,dx,aw,nleg,2d-16)            


      api=dacos(-1.d0)
	xi=(0.d0,1.d0)
	xii=(0.d0,-1.d0)
C. L'intervale de r

C. L'intervale de Theta
	eti=0.d0
	etf=api
C. L'intervale de Phi
	hii=0.d0
	hif=2*api

	qs=(0.d0,0.d0)
	do i=1,nleg
	do j=1,nleg
	do k=1,nleg

	ar=(d/2.d0)*(dx(i)+1.d0)
	et=(etf/2.d0)*(dx(j)+1.d0)
	hi=(hif/2.d0)*(dx(k)+1.d0)
C ..
C ..               arx,ary,arz Les composantes de vecteur r
C ..
	arx=ar*dcos(hi)*dsin(et)
	ary=ar*dsin(hi)*dsin(et)
	arz=ar*dcos(et)

c	ak=dsqrt(akx*akx+aky*aky+akz*akz)
C ..
C .. symbole 
C ..  			    adr === k.r  (Vecteur)
C .. 
	adr=adx*arx+ady*ary+adz*arz
	his=fr(i)
C ..
C ..            ax,ay ==> cos(theta), phi respectivement
C ..			  qylm ==> Les harmoniques Spheriques
C ..
	ax=dcos(et)
	ay=hi
	qylm= ylm(0,0.d0,ax,ay)


	tf=dconjg(qff(i,j,k))*his*cdexp(xi*adr)*qylm
C  .. L'INTEGRALE
	qs=qs+aw(i)*aw(j)*aw(k)*dsin(et)*ar*(d/2.d0)*
     $(etf/2.d0)*(hif/2.d0)*tf	 
	enddo
	enddo
	enddo


	tcn2s0=qs/(dsqrt((2*api))**3)

	end
C  ................................................................................................................
C  ..	                SUBROUTINE POUR CALCULER LA FONCTION D'ONDE RADIALE DE LA CIBLE
C  ..		
      Subroutine frc(d,nleg,fr2s)
	implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
	dimension e1s(2),e2s(4),a1s(2),a2s(4),dx(100),ax(100),aw(100)
	Dimension fr2s(nleg)
	data e1s/9.57350d0,15.4496d0/
	data e2s/1.955d0,2.8462d0,4.7746d0,7.7131d0/
	data a1s/-0.23171d0,-0.00442d0/
	data a2s/0.18201d0,0.66106d0,0.32372d0,-0.14244d0/
C  ..
      call GAULEG(-1.d0,1.d0,dx,aw,nleg,2d-16)


	do i=1,nleg
	ax(i)=(d/2.d0)*(dx(i)+1.d0)

	as1=0.d0


	do i1=1,2
	as1=as1+a1s(i1)*fa(e1s(i1),0)*dexp(-e1s(i1)*ax(i))

	as2=0.d0
	do j2=1,4
	
      as2=as2+a2s(j2)*fa(e2s(j2),1)*ax(i)
     $*dexp(-e2s(j2)*ax(i))
	
	enddo
	enddo
	fr2s(i)=as1+as2
	enddo
	return
	end
C  ..................................................................................................
      Subroutine fge(d,nleg,alp,ffe)
      Implicit doubleprecision (a-h)            
      Implicit complex*16 (o-z) 
      dimension ffe(100),dx(100),ax(100),aw(100)

      call GAULEG(-1.d0,1.d0,dx,aw,nleg,2d-16)						


      do i=1,nleg

      ax(i)=(d/2.d00)*(dx(i)+1.d0)
      ffe(i)=dexp(-alp*ax(i))
      enddo	    
      return 
      end
      function q0s(ae,az1,adx,ady,adz,akx,aky,akz)
c tfc de exp(-ae r)/r (pas de coef )
c dr exp(-ae r)/r exp(iu.r) exp(-ikd.r) exp(pi az1/2kd) 1F1(iaz1/kd,1,i(kdr+kd.r)/(2pi)**1.5
c gamma(1-iaz1/kd)
c adx,ady,adz composantes de u;  akx,aky,akz composantes de kd 
      implicit double precision (a-h)
      implicit complex*16 (o-z)
      api=3.141592654d00 
      xi=(0.0d00,1.00d00)
      al1=akx*akx+aky*aky+akz*akz
      ak=dsqrt(al1)
      akk=adx*adx+ady*ady+adz*adz
      aq=akk+al1-2.d00*(adx*akx+ady*aky+adz*akz)
      za=ae*ae+aq
      zab=ae*ae+akk-al1-2.d00*xi*ae*ak
      ya=az1/ak
      sz=1.d00-xi*ya 
      zf0=cdexp((-sz)*ulog(za))
      amod=zab*dconjg(zab)
      aer=.00001d00
      if  (amod.lt.aer) then 
      zg=1.d00
      go to 5120
      endif 
      zg=cdexp((-xi*ya)*ulog(zab))
 5120 z0s=2.d00**.5d00*zf0*zg/(api**.5d00)
c      q0s=uc(sz)*z0s*cdexp(api*ya/2.d00)
      q0s=z0s
      end

	Function t2pFX(avs,adx,ady,adz,akex,akey,akez,lf,l1,am1,d,imax)
	Implicit DoublePrecision (a-h)
	Implicit Complex*16 (o-z)
	Dimension au(9000),aw(9000),aq(9000),avs(9000)
	common /cv/ ivar
	parameter(lpmax=15)
      Dimension fc(lpmax+1),fcp(lpmax+1)
      Dimension gc(lpmax+1),gcp(lpmax+1)
      Dimension ffc(lpmax+1),ffcp(lpmax+1)
      Dimension ggc(lpmax+1),ggcp(lpmax+1)
C------------------------ CONSTANTS -----------------------
	xi=(0.d00,1.d00)
	api=dacos(-1.d0)
	az=1.d0
	ak0=0.d0
C----------------------------------------------------------

	ad=dsqrt(adx**2+ady**2+adz**2)
 	ake=dsqrt(akex**2+akey**2+akez**2)
	call angletf(adx,ady,adz,atk,afk)
 	call angletf(akex,akey,akez,atke,afke)
 	athk=dcos(atk)
	athke=dcos(atke)

C-----------------------------------------------------------

	h=d/imax
	ay=-az/ake
	akd=ake*d
	akdd=ake*(d-h)
	minl=0
	maxl=lpmax
	CALL COULFG(akd,ay,minl,maxl,FC,FCP,GC,GCP,AC,IRET)
	CALL COULFG(akdd,ay,minl,maxl,FFC,FFCP,GGC,GGCP,AC,IRET) 
 

C------------------------------------------------------------

C---------------------- Boucle de "l"--------------------------	 
	som=(0.0d00,0.0d00)
	do l=0,lf
	ll1=2*l+1

	al=real(l)
	al1=real(l1)

  
	call awp(l,ake,d,imax,avs,aw)
	call FOXGOD(l,d,imax,aw,au)
	
C----------------- Cl et N constant de Normalisation ---------------
     	aup=(au(imax+1) - au(imax-1))/2./h/ake	
	      ql1=au(imax)*FCP(l+1)-aup*FC(l+1)
	ql2=aup*(GC(l+1)+xi*FC(l+1))-au(imax)*(GCP(l+1)+xi*FCP(l+1))
            qcl=ql1/ql2
	qN=(FC(l+1)+qcl*(GC(l+1)+xi*FC(l+1)))/au(imax) 
	        aNs=qN*dconjg(qN)
	        aaN=dsqrt(aNs)
C------------------------ Déphasage -----------------------------
	deltaL=datan((FFC(l+1)*au(imax)-FC(l+1)*au(imax-1))
     $           /(GGC(l+1)*au(imax)-GC(l+1)*au(imax-1)))
	if (deltaL.gt.api) then
	    dlt=deltaL-api
	goto 80
	else
	    dlt=deltaL
80	endif
 
C----------------------------------------------------------------
	lmin=dabs(al-al1)
	lmax=l+l1

C------------------------ Boucle de " l' " --------------------------     	
	do lp=lmin,lmax
	alp=real(lp)	
C.        
C.		La Fonction / Integrale par TRAP
C.

c	aq(0)=0.0d0
	do i=0,imax
	ar=	h*i
	adr=ad*ar
	aq(i)=au(i)*fr2p(ar)*asphv(lp,adr)*ar

c	print*,aq(i)
	enddo
c	stop
c	call atrapeze(aq,imax,d,ares)
c      call simpsonr (ares,aq,imax,0.d0,d)
	call trap (ares,aq,imax,0.d0,d) 



C------------------------ Boucle de " m " -------------------------- 																												 
	do im=1,ll1
	am=-l+(im-1.)
	amp=-am-am1
C.
C. Les Ylm
C.
	ylmk=dconjg(ylm(lp,amp,athk,afk))
	ylmke=dconjg(ylm(l,am,athke,afke))
      dll=dlt
C.
C. Les Symboles 3j
	a3jj = alm(al,al1,alp,am,am1,amp)
c	print*,a3jj
C.  La Fonction final et la somme	
	if(ivar.eq.1) xc=qN*cdexp(xi*asigma(l,ake,az))
	if(ivar.eq.2) xc=qN*cdexp(-xi*asigma(l,ake,az))
	if(ivar.eq.3) xc=dconjg(qN)*cdexp(xi*asigma(l,ake,az))
	if(ivar.eq.4) xc=dconjg(qN)*cdexp(-xi*asigma(l,ake,az))
	xc=xc*ylmke*ylmk*((-xi)**l)*((xi)**lp)*a3jj
c     $*cdexp(xi*dll)*aaN 
	q2=xc*ares
c	print*,qN
c	stop
      som=som+q2

      enddo 
	enddo
  	enddo
	
c						   
	aN1=dsqrt(32.*api)/ake
 

	t2pFX=aN1*som

	return
	end
C . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . . .  . . . . . . . .  . . . . . . . . . . . . . .
