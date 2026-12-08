c
c  This file contains the Fourier transforms of the windowed and
c  difference kernels of 1/r in three dimensions.  It is
c  src/pdmk/kernel_FT.f of DMK reduced to the 3D Laplace kernel: the
c  two dispatchers keep their interfaces but stop for any other kernel
c  or dimension, and the transforms use the prolate window of this
c  library (l3d_prol_psiints, l3d_prol_psi) in place of
c  prolate_intvals and prol0eva, so that wprolate is not used.
c
      subroutine get_windowed_kernel_Fourier_transform(ikernel,
     1    rpars,dim,beta,
     2    bsize,rl,npw,hpw,ws,wprolate,nfourier,fhat)
c
c     compute the Fourier transform of the windowed kernel
c     (3D Laplace kernel only)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer dim,npw,nfourier,ikernel
      real *8 rpars(*),beta,bsize,rl,hpw,ws
      real *8 wprolate(*),fhat(0:nfourier)

      if (ikernel.ne.1 .or. dim.ne.3) then
         print *, 'drq: DMK supports only the 3D Laplace kernel'
         stop 91
      endif
      call l3d_windowed_kernel_Fourier_transform(dim,beta,
     1   bsize,rl,npw,hpw,ws,wprolate,nfourier,fhat)

      return
      end

C
C
C
      subroutine get_difference_kernel_Fourier_transform(ikernel,
     1    rpars,dim,beta,
     2    bsizesmall,bsizebig,npw,hpw,ws,wprolate,nfourier,fhat)
c
c     compute the Fourier transform of the difference kernel
c     (3D Laplace kernel only)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer dim,npw,nfourier,ikernel
      real *8 rpars(*),beta,bsizesmall,bsizebig,hpw,ws
      real *8 wprolate(*),fhat(0:nfourier)

      if (ikernel.ne.1 .or. dim.ne.3) then
         print *, 'drq: DMK supports only the 3D Laplace kernel'
         stop 91
      endif
      call l3d_difference_kernel_Fourier_transform(dim,beta,
     1   bsizesmall,bsizebig,npw,hpw,ws,wprolate,nfourier,fhat)

      return
      end

C
C
C
      subroutine l3d_difference_kernel_Fourier_transform(dim,beta,
     1    bsizesmall,bsizebig,npw,hpw,ws,wprolate,nfourier,fhat)
c
c     compute the Fourier transform of the difference kernel
c     of the 1/r kernel in three dimensions
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer dim,npw,nfourier
      real *8 beta,bsizesmall,bsizebig,hpw,ws
      real *8 wprolate(*)
      real *8 xs(1000),whts(1000),fvals(1000)
      real *8 x1(1000),x2(1000)
      real *8 fhat(0:nfourier)

      call l3d_prol_psiints(c0,c1,g0d2,c4)

      itype = 1
      nquad = 100
      call drq_legeexps(int(itype),int(nquad),xs,u,v,whts)

      do i=1,nquad
         x1(i)=(xs(i)+1.0d0)/2.0d0*bsizesmall
         x2(i)=(xs(i)+1.0d0)/2.0d0*bsizebig
      enddo

      do i=1,nquad
         xval=(xs(i)+1.0d0)/2.0d0
         call l3d_prol_psi(xval,fval,derpsi0)
         fvals(i)=fval*whts(i)/2.0d0/c0
      enddo

      bsizesmall2=bsizesmall*bsizesmall
      bsizebig2=bsizebig*bsizebig

      do i=0,nfourier
         rk=dsqrt(1.0d0*i)*hpw
         rk2=rk*rk
         fhat(i)=0.0d0
         do j=1,nquad
            fhat(i)=fhat(i)
     1         +(dcos(rk*x1(j))-dcos(rk*x2(j)))*fvals(j)
         enddo
         if (i.gt.0) then
            fhat(i)=fhat(i)*ws/rk2
         else
            fhat(i)=ws*g0d2*(bsizebig2-bsizesmall2)/2.0d0
         endif
      enddo

      return
      end

C
C
C
      subroutine l3d_windowed_kernel_Fourier_transform(dim,beta,
     1    bsize,rl,npw,hpw,ws,wprolate,nfourier,fhat)
c
c     compute the Fourier transform of the windowed kernel
c     of the 1/r kernel in three dimensions
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer dim,npw,nfourier
      real *8 beta,bsize,rl,hpw,ws
      real *8 wprolate(*)
      real *8 xs(1000),whts(1000),fvals(1000)
      real *8 fhat(0:nfourier)

      call l3d_prol_psiints(c0,tmp,g0d2,c4)
      c1 = c0*bsize

      itype = 1
      nquad = 100
      call drq_legeexps(int(itype),int(nquad),xs,u,v,whts)
      do i=1,nquad
         xs(i)=(xs(i)+1.0d0)/2.0d0*bsize
         whts(i)=whts(i)/2.0d0*bsize
      enddo

      do i=1,nquad
         xval=xs(i)/bsize
         call l3d_prol_psi(xval,fvals(i),derpsi0)
         fvals(i)=fvals(i)*whts(i)/c1
      enddo

      do i=0,nfourier
         rk=dsqrt(i*1.0d0)*hpw
         fhat(i)=0.0d0
         do j=1,nquad
            fhat(i)=fhat(i)+dcos(rk*xs(j))*fvals(j)
         enddo
         if (i.gt.0) then
            fhat(i)=fhat(i)*ws*2.0d0*(dsin(rk*rl/2.0d0)/rk)**2
         else
            fhat(i)=fhat(i)*ws*rl**2/2.0d0
         endif
      enddo

      return
      end
