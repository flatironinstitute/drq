c
c  This file is a trimmed copy of src/common/tensor_prod_routs.f of
c  DMK: the transforms of tensor-product expansions (drq_tens_prod_trans*)
c  and the evaluation of tensor-product Chebyshev expansions at targets
c  (pdmk_ortho_evalt_*).  The other routines were removed; the code is
c  unchanged.  The transforms are renamed with the prefix drq_ so that
c  the library can be linked with fmm3dbie, which contains routines of
c  the same names.
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     this is the end of the debugging code and the beginning
c     of the tensor product routines
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
c     This file contains a set of subroutines for the handling
c     of tensor product in n dimensions.
c     Following is a brief description of these
c     subroutines.
c
C*********************************************************************
c
c      real*8 -> real *8 tensor product transform
C
C*********************************************************************
c
c
c
C*********************************************************************
      subroutine drq_tens_prod_trans(ndim,nin,fin,nout,fout,umat,ifadd)
C*********************************************************************
c
c     this subroutine transform the input data given on a tensor product grid
c     to the output data of different size.
c
c     input:
c     ndim - dimension of the tensor
c     nin - order of the expansion in each dimension of the input tensor
c     fin - input tensor
c     nout - order of the expansion in each dimension of the output tensor
c     umat - 1D transformation matrices along each direction
c     ifadd - whether the original output tensor is added
c
c     output:
c     fout - output tensor
c
      implicit none
      integer nin,nout,ndim,ifadd
      real *8 fin(nin**ndim)
      real *8 fout(nout**ndim)

      real *8 umat(nout,nin,ndim)

      if (ndim.eq.1) then
         call drq_tens_prod_trans_1d(nin,fin,nout,fout,umat,ifadd)
      elseif (ndim.eq.2) then
         call drq_tens_prod_trans_2d(nin,fin,nout,fout,umat,ifadd)
      elseif (ndim.eq.3) then
         call drq_tens_prod_trans_3d(nin,fin,nout,fout,umat,ifadd)
      endif

      return
      end subroutine
c
c
c
      subroutine drq_tens_prod_trans_1d(nin,fin,nout,fout,umat,ifadd)
      implicit none
      integer nin,nout,i,j,ifadd
      real *8 fin(nin)
      real *8 fout(nout),fout0(nout)
      real *8 umat(nout,nin)
      real *8 dd

      do j=1,nout
         dd=0
         do i=1,nin
            dd=dd+umat(j,i)*fin(i)
         enddo
         fout0(j)=dd
      enddo

      if (ifadd .eq. 1) then
         do j=1,nout
            fout(j)=fout(j)+fout0(j)
         enddo
      else
         do j=1,nout
            fout(j)=fout0(j)
         enddo
      endif

      return
      end
c
c
c
c
      subroutine drq_tens_prod_trans_2d(nin,fin,nout,fout,umat,ifadd)
      implicit none
      integer nin,nout,ifadd
      real *8 alpha,beta
      real *8 fin(nin,nin)
      real *8 fout(nout,nout)

      real *8 umat(nout,nin,2)

      real *8 ff(nin,nout)

      alpha=1.0d0
      beta=0.0d0

c     transform in y
      call dgemm('n','t',nin,nout,nin,alpha,
     1    fin,nin,umat(1,1,2),nout,beta,ff,nin)

      beta=ifadd*1.0d0
c     transform in x
      call dgemm('n','n',nout,nout,nin,alpha,
     1    umat,nout,ff,nin,beta,fout,nout)

      return
      end
c
c
c
c
c
c
      subroutine drq_tens_prod_trans_3d(nin,fin,nout,fout,umat,ifadd)
      implicit none
      integer nin,nout,j1,j2,k3,ifadd
      real *8 alpha,beta
      real *8 fin(nin,nin,nin)
      real *8 fout(nout,nout,nout)

      real *8 umat(nout,nin,3)

      real *8 ff(nin,nin,nout)
      real *8 fft(nin,nout,nin)
      real *8 ff2(nout,nout,nin)


      alpha=1.0d0
      beta=0.0d0

c     transform in z
      call dgemm('n','t',nin*nin,nout,nin,alpha,
     1    fin,nin*nin,umat(1,1,3),nout,beta,ff,nin*nin)

      do j1=1,nin
      do k3=1,nout
      do j2=1,nin
         fft(j2,k3,j1)=ff(j1,j2,k3)
      enddo
      enddo
      enddo

c     transform in y
      call dgemm('n','n',nout,nout*nin,nin,alpha,
     1    umat(1,1,2),nout,fft,nin,beta,ff2,nout)

c     transform in x
      beta = ifadd*1.0d0
      call dgemm('n','t',nout,nout*nout,nin,alpha,
     1    umat,nout,ff2,nout*nout,beta,fout,nout)

      return
      end
c
c
c
c
      subroutine drq_tens_prod_trans_add(ndim,nvec,nin,fin,nout,fout,
     1    umat)
c     ifadd = 1
c     additional input:
c     nvec - number of input tensors
c
      implicit none
      integer ndim,nvec,nin,nout,iv,j,ifadd
      real *8 fin(nin**ndim,nvec)
      real *8 fout(nout**ndim,nvec)
      real *8 umat(nout,nin,ndim)

      ifadd=1
      do iv=1,nvec
         call drq_tens_prod_trans(ndim,nin,fin(1,iv),nout,fout(1,iv),
     1       umat,ifadd)
      enddo

      return
      end
c
c
c
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     evaluate tensor product polynomial expansion at
c     given target points
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine pdmk_ortho_evalt_nd(ndim,nd,norder,coefs,
     1    nt,targ,cen,sc,pot)
c     evaluate potential at targets given its tensor product polynomial expansion
c     coefficients
c
c     input:
c     nd - number of coefficient vectors
c     norder - polynomial expansion order
c     coefs - polynomial expansion coefficients
c     nt - number of targets
c     targ - coordinates of targets
c     cen - coordinates of the center of the box
c     sc - scaling factor that scales the points in the box to the standard interval [-1,1]
c
c     output:
c     pot - potential at targets
c
      implicit real *8 (a-h,o-z)
      real *8 coefs(norder**ndim,nd)
      real *8 targ(ndim,nt),pot(nd,nt),cen(ndim)

      if (ndim.eq.2) then
         call pdmk_ortho_evalt_2d(nd,norder,coefs,
     1       nt,targ,cen,sc,pot)
      elseif (ndim.eq.3) then
         call pdmk_ortho_evalt_3d(nd,norder,coefs,
     1       nt,targ,cen,sc,pot)
      endif

      return
      end
c
c
c
c
      subroutine pdmk_ortho_evalt_2d(nd,norder,coefs,
     1    nt,targ,cen,sc,pot)
c     evaluate potential at targets given its tensor product polynomial expansion
c     coefficients
c
c     input:
c     nd - number of coefficient vectors
c     norder - polynomial expansion order
c     coefs - polynomial expansion coefficients
c     nt - number of targets
c     targ - coordinates of targets
c     cen - coordinates of the center of the box
c     sc - scaling factor that scales the points in the box to the standard interval [-1,1]
c
c     output:
c     pot - potential at targets
c
      implicit real *8 (a-h,o-z)
      real *8 coefs(norder,norder,nd)
      real *8 targ(2,nt),pot(nd,nt),cen(2)

      real *8, allocatable :: tmp(:,:)
      real *8, allocatable :: px(:,:),py(:,:)

      allocate(px(norder,nt))
      allocate(py(norder,nt))

      allocate(tmp(norder,nt))

      do i=1,nt
         x=(targ(1,i)-cen(1))*sc
         call drq_chebpols(x,norder-1,px(1,i))
      enddo

      do i=1,nt
         y=(targ(2,i)-cen(2))*sc
         call drq_chebpols(y,norder-1,py(1,i))
      enddo

      alpha=1.0d0
      beta=0.0d0
c
c      incx=1
c      incy=1
      do ind=1,nd
c        transform in y
         call dgemm('n','n',norder,nt,norder,alpha,
     1       coefs(1,1,ind),norder,py,norder,beta,
     2       tmp,norder)

c
         do k=1,nt
            pp=0
            do i=1,norder
               pp=pp+tmp(i,k)*px(i,k)
            enddo
            pot(ind,k)=pot(ind,k)+pp
         enddo
      enddo

      return
      end
c
c
c
c
c
      subroutine pdmk_ortho_evalt_3d(nd,norder,coefs,
     1    nt,targ,cen,sc,pot)
c     evaluate potential at targets given its tensor product polynomial expansion
c     coefficients
c
c     input:
c     nd - number of coefficient vectors
c     norder - polynomial expansion order
c     coefs - polynomial expansion coefficients
c     nt - number of targets
c     targ - coordinates of targets
c     cen - coordinates of the center of the box
c     sc - scaling factor that scales the points in the box to the standard interval [-1,1]
c
c     output:
c     pot - potential at targets
c
      implicit real *8 (a-h,o-z)
      real *8 coefs(norder,norder,norder,nd)
      real *8 targ(3,nt),pot(nd,nt),cen(3)

      real *8, allocatable :: tmp(:,:,:),tmp2(:,:)
      real *8, allocatable :: px(:,:),py(:,:),pz(:,:)

      allocate(px(norder,nt))
      allocate(py(norder,nt))
      allocate(pz(norder,nt))

      allocate(tmp(norder,norder,nt))
      allocate(tmp2(norder,nt))

      do i=1,nt
         x=(targ(1,i)-cen(1))*sc
         call drq_chebpols(x,norder-1,px(1,i))
      enddo

      do i=1,nt
         y=(targ(2,i)-cen(2))*sc
         call drq_chebpols(y,norder-1,py(1,i))
      enddo

      do i=1,nt
         z=(targ(3,i)-cen(3))*sc
         call drq_chebpols(z,norder-1,pz(1,i))
      enddo

      alpha=1.0d0
      beta=0.0d0
c
c      incx=1
c      incy=1
      do ind=1,nd
c        transform in z
         call dgemm('n','n',norder*norder,nt,norder,alpha,
     1       coefs(1,1,1,ind),norder*norder,pz,norder,beta,
     2       tmp,norder*norder)

c
         do k=1,nt
            do i=1,norder
               pp=0
               do j=1,norder
                  pp=pp+tmp(j,i,k)*px(j,k)
               enddo
               tmp2(i,k)=pp
            enddo
c            call dgemv('t',norder,norder,alpha,tmp(1,1,k),
c     1          norder,px(1,k),incx,beta,tmp2(1,k),incy)
         enddo

         do k=1,nt
            pp=0
            do i=1,norder
               pp=pp+tmp2(i,k)*py(i,k)
            enddo
            pot(ind,k)=pot(ind,k)+pp
         enddo
      enddo

      return
      end
c
c
c
c
