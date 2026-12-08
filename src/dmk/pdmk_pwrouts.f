c
c  This file is a copy of src/pdmk/pdmk_pwrouts.f of DMK: proxy charges
c  of point sources, the tensor-product Fourier transform of a radial
c  kernel, and zeroing of coefficient arrays.
c  pdmk_charge2proxycharge_3d was rewritten as a blocked loop with the
c  same interface.  The routines l3d_dmk_cd2proxy (proxy charges of
c  charges and dipoles together) and drq_chebders (Chebyshev
c  polynomials and their derivatives; named so because chebpolders of
c  DMK has another interface) are ours.
c
c
c
c
c
c
c
c*********************************************************************
C
C     charges at arbitrary locations -> tensor product proxy charges
C
C*********************************************************************
      subroutine pdmk_charge2proxycharge(ndim,nd,norder,
     1    ns,sources,charge,cen,sc,coefs)
c     use "anterpolation" to assign equivalent charges on the tensor product grid.
c     actually, it returns the polynomial expansion coefficients when those equivalent
c     charges are regarded as polynomial values.
c
c     input:
c     nd - number of coefficient vectors
c     norder - polynomial expansion order
c     ns - number of sources
c     sources - coordinates of sources
c     cen - coordinates of the center of the box
c     sc - scaling factor that scales the points in the box to the standard interval [-1,1]
c
c     output:
c     coefs - polynomial expansion coefficients for given charges
c
      implicit none
      integer nd,ns,norder,ndim
      real *8 charge(nd,ns)
      real *8 coefs(norder**ndim,nd)
      real *8 sources(ndim,ns),cen(ndim)
      real *8 sc

      if (ndim.eq.2) then
         call pdmk_charge2proxycharge_2d(nd,norder,
     1       ns,sources,charge,cen,sc,coefs)
      elseif (ndim.eq.3) then
         call pdmk_charge2proxycharge_3d(nd,norder,
     1       ns,sources,charge,cen,sc,coefs)
      endif

      return
      end
c
c
c
c
      subroutine pdmk_charge2proxycharge_2d(nd,norder,
     1    ns,sources,charge,cen,sc,coefs)
      implicit none
      integer nd,ns,norder,i,j,k,ind,m
      real *8 charge(nd,ns)
      real *8 coefs(norder,norder,nd)
      real *8 sources(2,ns),cen(2)
      real *8 sc,dd,x,y,z,alpha,beta

      real *8, allocatable :: px(:,:),py(:,:)
      real *8, allocatable :: dy(:,:)

      allocate(dy(ns,norder))

      allocate(px(norder,ns))
      allocate(py(norder,ns))

      do i=1,ns
         x=(sources(1,i)-cen(1))*sc
         call drq_chebpols(x,norder-1,px(1,i))
      enddo

      do i=1,ns
         y=(sources(2,i)-cen(2))*sc
         call drq_chebpols(y,norder-1,py(1,i))
      enddo

      alpha=1.0d0
      beta=1.0d0

      do ind=1,nd
         do k=1,norder
         do m=1,ns
            dy(m,k)=charge(ind,m)*py(k,m)
         enddo
         enddo

         call dgemm('n','n',norder,norder,ns,alpha,
     1       px,norder,dy,ns,
     2       beta,coefs(1,1,ind),norder)
      enddo

      return
      end
c
c
c
c
c
      subroutine pdmk_charge2proxycharge_3d(nd,norder,
     1    ns,sources,charge,cen,sc,coefs)
c     coefs is accumulated as an norder^2 by norder*nd matrix: for
c     each block of sources, the products T_i(x)T_j(y) (norder^2 by
c     block) times T_k(z) scaled by each density (block by norder*nd).
c     The x-y products are thus formed once for all densities, and the
c     blocks stay in cache.
      implicit none
      integer nd,ns,norder,i,j,k,ind,m,m0,mb,nb,n2
      parameter (nb=128)
      real *8 charge(nd,ns)
      real *8 coefs(norder,norder,norder,nd)
      real *8 sources(3,ns),cen(3)
      real *8 sc,x,y,z,alpha,beta

      real *8, allocatable :: px(:),py(:),pz(:)
      real *8, allocatable :: pxy(:,:),bz(:,:)

      n2=norder*norder
      allocate(px(norder),py(norder),pz(norder))
      allocate(pxy(n2,nb),bz(nb,norder*nd))

      alpha=1.0d0
      beta=1.0d0

      do m0=1,ns,nb
         mb=min(nb,ns-m0+1)
         do m=1,mb
            x=(sources(1,m0+m-1)-cen(1))*sc
            y=(sources(2,m0+m-1)-cen(2))*sc
            z=(sources(3,m0+m-1)-cen(3))*sc
            call drq_chebpols(x,norder-1,px)
            call drq_chebpols(y,norder-1,py)
            call drq_chebpols(z,norder-1,pz)
            do j=1,norder
            do i=1,norder
               pxy(i+(j-1)*norder,m)=px(i)*py(j)
            enddo
            enddo
            do ind=1,nd
            do k=1,norder
               bz(m,k+(ind-1)*norder)=pz(k)*charge(ind,m0+m-1)
            enddo
            enddo
         enddo

         call dgemm('n','n',n2,norder*nd,mb,alpha,
     1       pxy,n2,bz,nb,beta,coefs,n2)
      enddo

      return
      end
c
c
c
c
c
      subroutine l3d_dmk_cd2proxy(nd,ifcharge,norder,
     1    ns,sources,dens,cen,sc,coefs)
c
c  Add to coefs the proxy charges of charges and dipoles together, for
c  the expansion of the kernel in the source variable: a dipole with
c  vector v at the point (x,y,z) contributes v.grad T_i(x)T_j(y)T_k(z),
c  with the derivatives of the Chebyshev polynomials, so that the
c  dipoles need no proxy densities of their own.  Each block of sources
c  is one matrix product of inner dimension twice the block size:
c    [T_iT_j | T_i'T_jv_x+T_iT_j'v_y] [qT_k+T_k'v_z ; T_k].
c
c  Input arguments:
c    - nd: integer
c        number of densities
c    - ifcharge: integer
c        1 if the sources have charges
c    - norder: integer
c        order of the proxy charges in each dimension
c    - ns: integer
c        number of sources
c    - sources: real *8 (3,ns)
c        the sources
c    - dens: real *8 (*)
c        for each source, the nd charges (if ifcharge = 1) and then
c        the nd x-, y- and z-components of the dipole vectors
c    - cen: real *8 (3)
c        center of the box
c    - sc: real *8
c        2 divided by the side of the box
c
c  Input/output arguments:
c    - coefs: real *8 (norder,norder,norder,nd)
c        the proxy charges, incremented
c
      implicit none
      integer nd,ifcharge,ns,norder,i,j,k,ind,m,m0,mb,nb,n2,ndin
      integer id
      parameter (nb=128)
      real *8 dens(*)
      real *8 coefs(norder,norder,norder,nd)
      real *8 sources(3,ns),cen(3)
      real *8 sc,x,y,z,alpha,beta,q,vx,vy,vz

      real *8, allocatable :: px(:),py(:),pz(:),dx(:),dy(:),dz(:)
      real *8, allocatable :: pxy(:,:),bz(:,:)

      n2=norder*norder
      ndin=nd*(ifcharge+3)
      allocate(px(norder),py(norder),pz(norder))
      allocate(dx(norder),dy(norder),dz(norder))
      allocate(pxy(n2,2*nb),bz(2*nb,norder))

      alpha=1.0d0
      beta=1.0d0

      do ind=1,nd
      do m0=1,ns,nb
         mb=min(nb,ns-m0+1)
         do m=1,mb
            x=(sources(1,m0+m-1)-cen(1))*sc
            y=(sources(2,m0+m-1)-cen(2))*sc
            z=(sources(3,m0+m-1)-cen(3))*sc
            call drq_chebders(x,norder,px,dx)
            call drq_chebders(y,norder,py,dy)
            call drq_chebders(z,norder,pz,dz)
            id=(m0+m-2)*ndin+ifcharge*nd+ind
            q=0
            if (ifcharge.eq.1) q=dens((m0+m-2)*ndin+ind)
            vx=dens(id)*sc
            vy=dens(id+nd)*sc
            vz=dens(id+2*nd)*sc
            do j=1,norder
            do i=1,norder
               pxy(i+(j-1)*norder,m)=px(i)*py(j)
               pxy(i+(j-1)*norder,mb+m)=dx(i)*py(j)*vx
     1            +px(i)*dy(j)*vy
            enddo
            enddo
            do k=1,norder
               bz(m,k)=pz(k)*q+dz(k)*vz
               bz(mb+m,k)=pz(k)
            enddo
         enddo

         call dgemm('n','n',n2,norder,2*mb,alpha,
     1       pxy,n2,bz,2*nb,beta,coefs(1,1,1,ind),n2)
      enddo
      enddo

      return
      end
c
c
c
c
c
      subroutine drq_chebders(x,n,pols,ders)
c
c  The Chebyshev polynomials T_0, ..., T_{n-1} at x and their
c  derivatives, T_k' = k U_{k-1}.
c
c  Input arguments:
c    - x: real *8
c        the point
c    - n: integer
c        number of polynomials, n >= 1
c
c  Output arguments:
c    - pols: real *8 (n)
c        T_{k-1}(x) in entry k
c    - ders: real *8 (n)
c        T_{k-1}'(x) in entry k
c
      implicit none
      integer n,k
      real *8 x,pols(n),ders(n),u0,u1,u2

      pols(1)=1
      ders(1)=0
      if (n.eq.1) return
      pols(2)=x
      ders(2)=1
      u0=1
      u1=2*x
      do k=3,n
         pols(k)=2*x*pols(k-1)-pols(k-2)
         ders(k)=(k-1)*u1
         u2=2*x*u1-u0
         u0=u1
         u1=u2
      enddo

      return
      end
c
c
c
c
c*********************************************************************
C
C     compute the full tensor product Fourier transform of the kernel
c     from its 1D radial Fourier transform
C
C*********************************************************************
      subroutine mk_tensor_product_Fourier_transform(dim,
     1    npw,nfourier,fhat,nexp,pswfft)
C
C     This subroutine precomputes the tensor product Fourier transform
C     in dimension dim via its Fourier transform along the radial direction
C
C     INPUT
C
c     dim      = dimension of the underlying space
c     npw      = number of Fourier modes in each dimension
C     nexp     = number of terms in the full plane-wave expansion
c     nfourier = number of Fourier modes along the radial direction
c     fhat     = Fourier transform of the difference kernel along
c                the radial direction
c
C     OUTPUT:
C
C     pswfft - tensor product Fourier transform of the difference kernel
c
      implicit none
      integer dim,nexp,nfourier
      integer j,j1,j2,j3,k2,npw,npw2,j1p,j2p

      real *8 pswfft(nexp),fhat(0:nfourier)


      npw2=npw/2

      j=0
      if (dim.eq.1) then
         do j1=-npw2,0
            j=j+1
            k2 = j1*j1
            pswfft(j) = fhat(k2)
         enddo
      elseif (dim.eq.2) then
         do j2=-npw2,0
         do j1=-npw2,(npw-1)/2
            j=j+1
c           for symmetric trapezoidal rule - npw odd
            k2 = j1*j1+j2*j2
            pswfft(j) = fhat(k2)
         enddo
         enddo
      elseif (dim.eq.3) then
c        for symmetric trapezoidal rule - npw odd
         do j3=-npw2,0
         do j2=-npw2,(npw-1)/2
         do j1=-npw2,(npw-1)/2
            j=j+1
c           for symmetric trapezoidal rule - npw odd
            k2 = j1*j1+j2*j2+j3*j3
            pswfft(j) = fhat(k2)
         enddo
         enddo
         enddo
      endif

      return
      end
c
c
c
C
      subroutine pdmk_coefsp_zero(nd,nexp,coefsp)
C     Initialize the polynomial expansion to zero.
      implicit none
      integer nd,ind,nexp,j
      real *8 coefsp(nexp,nd)

C
      do ind=1,nd
         do j=1,nexp
            coefsp(j,ind) = 0
         enddo
      enddo
c
      return
      end
c
C
