c
c  This file contains utilities copied from DMK (src/common): dcopy_f77
c  (lapack_f77.f, here with the strides incx and incy), mesh2d
c  (voltab2d.f), meshnd and mesh3d (voltab3d.f), and get_child_box_sign
c  (pts_tree.f).
c
      subroutine dcopy_f77(n,a,incx,b,incy)
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer n,incx,incy
      real *8 a(*),b(*)

      ix = 1
      iy = 1
      do i = 1,n
         b(iy) = a(ix)
         ix = ix + incx
         iy = iy + incy
      enddo

      return
      end

C
C
C
      subroutine mesh2d(x,nx,y,ny,xy)
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer nx,ny
      real *8 x(*),y(*),xy(2,*)

      ind = 0
      do iy = 1,ny
         do ix = 1,nx
            ind = ind + 1
            xy(1,ind) = x(ix)
            xy(2,ind) = y(iy)
         enddo
      enddo

      return
      end

      subroutine meshnd(ndim,x1d,nx,xnd)
      implicit real *8 (a-h,o-z)
      dimension x1d(nx),xnd(ndim,*)

      if (ndim.eq.2) then
         call mesh2d(x1d,nx,x1d,nx,xnd)
      elseif (ndim.eq.3) then
         call mesh3d(x1d,nx,x1d,nx,x1d,nx,xnd)
      endif

      return
      end


      subroutine mesh3d(x,nx,y,ny,z,nz,xyz)
      implicit real *8 (a-h,o-z)
      dimension x(*), y(*), z(*), xyz(3,*)

      ind = 0
      do iz = 1,nz
         do iy = 1,ny
            do ix = 1,nx
               ind = ind+1
               xyz(1,ind) = x(ix)
               xyz(2,ind) = y(iy)
               xyz(3,ind) = z(iz)
            enddo
         enddo
      enddo

      return
      end
c
c
c
      subroutine get_child_box_sign(ndim,isgn)
c     This subroutine computes the signs of all child boxes
c     The convention is as follows.
c
c     1d - 1:m 2:p
c
c     2d - 1:mm
c          2:pm
c          3:mp
c          4:pp
c
c     3d - 1:mmm
c          2:pmm
c          3:mpm
c          4:ppm
c          5:mmp
c          6:pmp
c          7:mpp
c          8:ppp
c
c     input:
c     ndim - dimension of the underlying space
c
c     output:
c     isgn - integer(ndim,2**ndim)
c            the signs of the center coordinates of each child box,
c            when the center of the parent box is at the origin
c
      implicit none
      integer ndim,isgn(ndim,2**ndim)
      integer mc,i,j,k,istep

      mc = 2**ndim
      do j = 1,ndim
         isgn(j,1) = -1
      enddo

      do j = 1,ndim
         istep = 2**(j-1)
         do i = 1,mc,istep
            if (i.gt.1) isgn(j,i) = -isgn(j,i-istep)
            do k = 1,istep-1
               isgn(j,i+k) = isgn(j,i)
            enddo
         enddo
      enddo

      return
      end
