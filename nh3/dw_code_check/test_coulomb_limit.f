      implicit doubleprecision (a-h)
      implicit complex*16 (o-z)
      dimension avs(9000),or(32)
      common /cv/ ivar
      d=10.d0 ; imax=4000 ; lf=14
      do k=1,imax+1
         avs(k)=-1.d0/(d/imax*k)
      enddo
      ake=dsqrt(10.d0*0.07349793195d0)
      do ivar=0,4
      n=0
      do ic=1,4
       if(ic.eq.1) then ; apx=0.3d0;apy=0.d0;apz=-0.8d0 ; endif
       if(ic.eq.2) then ; apx=-0.5d0;apy=0.2d0;apz=0.4d0 ; endif
       if(ic.eq.3) then ; apx=0.9d0;apy=-0.3d0;apz=0.1d0 ; endif
       if(ic.eq.4) then ; apx=0.05d0;apy=0.0d0;apz=1.3d0 ; endif
       do it=1,4
        ate=(it-1)*1.5d0+0.2d0
        aex=ake*dsin(ate); aey=0.d0; aez=ake*dcos(ate)
        do im=0,1
         am=dble(im)
         oa=t2p(1.d0,apx,apy,apz,aex,aey,aez,am)
         if (ivar.eq.0) then
          ob=t2pDW(avs,apx,apy,apz,aex,aey,aez,lf,1,am,d,imax)
         else
          ob=t2pFX(avs,apx,apy,apz,aex,aey,aez,lf,1,am,d,imax)
         endif
         n=n+1
         or(n)=ob/oa
        enddo
       enddo
      enddo
      om=sum(or(1:n))/n
      as=dsqrt(sum(cdabs(or(1:n)-om)**2)/n)/cdabs(om)
      write(*,'(A,I2,A,2F9.4,A,F8.4)') ' variant',ivar,' mean ratio',om,
     $ '  rel. spread',as
      enddo
      end
