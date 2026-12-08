c
c  This file contains the evaluation of the local expansion of a DMK box
c  at the targets of one leaf, with the lowest orders that meet an
c  absolute tolerance.
c
c  Routines in this file:
c    - l3d_dmk_leaf_eval: local expansion of a box at targets in it,
c        with truncation and splitting
c    - l3d_dmk_leaf_split: whether a box is split
c    - l3d_dmk_leaf_box: evaluation on one box and, recursively, its
c        children
c    - l3d_dmk_half_mats: restriction of a Chebyshev series to the
c        halves of [-1,1]
c    - l3d_dmk_cube_order: lowest order whose dropped coefficients
c        meet a tolerance
c    - l3d_dmk_cube_copy: leading block of the coefficients
c    - l3d_dmk_restrict: series on a child of the box
c    - l3d_dmk_cheb_eval: evaluation of a series at targets, in chunks
c
      subroutine l3d_dmk_leaf_eval(norder,coefs,cen,bsize,tol,nt,
     1   targ,pot)
c
c  Add to pot the local expansion of a box at nt targets in the box.
c  The expansion is a tensor-product Chebyshev series of order norder.
c  Away from the sources its coefficients decay fast, and on a box with
c  many targets a smaller box needs a lower order.  The routine
c    - truncates the series to the smallest cube of orders whose
c      dropped coefficients sum to at most the tolerance (|T_k| <= 1 on
c      the box, so this bounds the error at every target);
c    - splits a box with many targets into its eight children, where
c      the series is re-expanded exactly and truncated again;
c    - evaluates the remaining boxes in chunks of targets small enough
c      for the work array to stay in cache.
c  The tolerance is halved at each split, so the truncation errors
c  along any chain of boxes sum to at most tol.
c
c  Input arguments:
c    - norder: integer
c        order of the expansion in each dimension
c    - coefs: real *8 (norder**3)
c        the coefficients, as an array (norder,norder,norder) whose
c        entry (i,j,k) multiplies T_{i-1}(x) T_{j-1}(y) T_{k-1}(z),
c        with the box mapped to [-1,1]**3
c    - cen: real *8 (3)
c        center of the box
c    - bsize: real *8
c        side of the box
c    - tol: real *8
c        absolute tolerance on the truncation error
c    - nt: integer
c        number of targets
c    - targ: real *8 (3,nt)
c        the targets, all in the box
c
c  Input/output arguments:
c    - pot: real *8 (nt)
c        incremented by the expansion at the targets
c
      implicit none
      integer norder,nt
      real *8 coefs(norder**3),cen(3),bsize,tol,targ(3,nt),pot(nt)
      integer i,m,maxdep
      parameter (maxdep = 8)
      logical l3d_dmk_leaf_split
      real *8, allocatable :: rmat(:,:,:)
      real *8, allocatable :: tx(:,:),tsc(:,:),pt(:),c(:),work(:)
      integer, allocatable :: idx(:),isc(:),jsc(:)

      if (nt.le.0) return
      call l3d_dmk_cube_order(norder,coefs,0.5d0*tol,m)
c     a box that is not split needs no copy of its targets
      if (.not.l3d_dmk_leaf_split(nt,m,0,maxdep)) then
         if (m.eq.norder) then
            call l3d_dmk_cheb_eval(m,coefs,cen(1),cen(2),cen(3),
     1         0.5d0*bsize,nt,targ,pot)
         else
            allocate(c(m**3))
            call l3d_dmk_cube_copy(norder,coefs,m,c)
            call l3d_dmk_cheb_eval(m,c,cen(1),cen(2),cen(3),
     1         0.5d0*bsize,nt,targ,pot)
            deallocate(c)
         endif
         return
      endif

      allocate(rmat(norder,norder,2))
      allocate(tx(3,nt),tsc(3,nt),pt(nt),idx(nt),isc(nt),jsc(nt))
      allocate(c(norder**3*(maxdep+1)),work(max(nt,norder**3)))
      do i = 1,nt
         tx(1,i) = (targ(1,i)-cen(1))*2.0d0/bsize
         tx(2,i) = (targ(2,i)-cen(2))*2.0d0/bsize
         tx(3,i) = (targ(3,i)-cen(3))*2.0d0/bsize
         idx(i) = i
         pt(i) = 0.0d0
      enddo
      call l3d_dmk_half_mats(norder,rmat)
      call l3d_dmk_cube_copy(norder,coefs,m,c)
      call l3d_dmk_leaf_box(norder,rmat,m,c,0.0d0,0.0d0,0.0d0,
     1   1.0d0,0.25d0*tol,0,maxdep,nt,tx,pt,idx,tsc,isc,jsc,work)
      do i = 1,nt
         pot(idx(i)) = pot(idx(i)) + pt(i)
      enddo
      deallocate(rmat,tx,tsc,pt,idx,isc,jsc,c,work)
      return
      end
c
c
c
      logical function l3d_dmk_leaf_split(nt,m,idep,maxdep)
c
c  Whether a box with nt targets and a series of order m at depth idep
c  (at most maxdep) is split: when the targets pay for the eight
c  re-expansions (about 6 m**4 flops each) with a lower order (2 m**3
c  flops per target).
c
c  Input arguments:
c    - nt: integer
c        number of targets in the box
c    - m: integer
c        order of the series of the box
c    - idep: integer
c        depth of the box
c    - maxdep: integer
c        largest depth
c
      implicit none
      integer nt,m,idep,maxdep

      l3d_dmk_leaf_split = nt.gt.32*m .and. m.gt.4 .and.
     1   idep.lt.maxdep
      return
      end
c
c
c
      recursive subroutine l3d_dmk_leaf_box(nmax,rmat,m,c,x0,y0,
     1   z0,hs,tol,idep,maxdep,nt,tx,pt,idx,tsc,isc,jsc,work)
c
c  One box of the evaluation of l3d_dmk_leaf_eval, in the coordinates
c  of the box of the expansion, where that box is [-1,1]**3.  The box
c  is evaluated at its targets or, if l3d_dmk_leaf_split says so,
c  split into its children, which are evaluated with their own
c  truncated series.  The targets are reordered in place.
c
c  Input arguments:
c    - nmax: integer
c        leading dimension of rmat
c    - rmat: real *8 (nmax,nmax,2)
c        restriction matrices of l3d_dmk_half_mats
c    - m: integer
c        order of the series of the box
c    - x0: real *8
c        x-coordinate of the center of the box
c    - y0: real *8
c        y-coordinate of the center of the box
c    - z0: real *8
c        z-coordinate of the center of the box
c    - hs: real *8
c        half side of the box
c    - tol: real *8
c        tolerance on the truncation errors below the box
c    - idep: integer
c        depth of the box
c    - maxdep: integer
c        largest depth
c    - nt: integer
c        number of targets in the box
c
c  Input/output arguments:
c    - c: real *8 (*)
c        the series of the box (m**3 values), followed by room for the
c        series of the boxes below it
c    - tx: real *8 (3,nt)
c        the targets; reordered
c    - pt: real *8 (nt)
c        incremented by the series at the targets; reordered with them
c    - idx: integer (nt)
c        index of each target in the input order; reordered with them
c    - tsc: real *8 (3,nt)
c        work array
c    - isc: integer (nt)
c        work array
c    - jsc: integer (nt)
c        work array
c    - work: real *8 (*)
c        work array of max(nt,m**3) values
c
      implicit none
      integer nmax,m,idep,maxdep,nt,idx(nt),isc(nt),jsc(nt)
      real *8 rmat(nmax,nmax,2),c(*),x0,y0,z0,hs,tol
      real *8 tx(3,nt),pt(nt),tsc(3,nt),work(*)
      integer i,j,k,ich,ix,iy,iz,mc,nc,istart(9),icnt(8),ipos(8)
      logical l3d_dmk_leaf_split
      real *8 xc,yc,zc

      if (.not.l3d_dmk_leaf_split(nt,m,idep,maxdep)) then
         call l3d_dmk_cheb_eval(m,c,x0,y0,z0,hs,nt,tx,pt)
         return
      endif

      do ich = 1,8
         icnt(ich) = 0
      enddo
      do i = 1,nt
         ich = 1
         if (tx(1,i).gt.x0) ich = ich + 1
         if (tx(2,i).gt.y0) ich = ich + 2
         if (tx(3,i).gt.z0) ich = ich + 4
         isc(i) = ich
         icnt(ich) = icnt(ich) + 1
      enddo
      istart(1) = 1
      do ich = 1,8
         istart(ich+1) = istart(ich) + icnt(ich)
         ipos(ich) = istart(ich)
      enddo
      do i = 1,nt
         ich = isc(i)
         j = ipos(ich)
         ipos(ich) = j + 1
         tsc(1,j) = tx(1,i)
         tsc(2,j) = tx(2,i)
         tsc(3,j) = tx(3,i)
         work(j) = pt(i)
         jsc(j) = idx(i)
      enddo
      do j = 1,nt
         tx(1,j) = tsc(1,j)
         tx(2,j) = tsc(2,j)
         tx(3,j) = tsc(3,j)
         pt(j) = work(j)
         idx(j) = jsc(j)
      enddo

      do ich = 1,8
         if (icnt(ich).gt.0) then
            ix = 1 + mod(ich-1,2)
            iy = 1 + mod((ich-1)/2,2)
            iz = 1 + (ich-1)/4
            xc = x0 + (2*ix-3)*0.5d0*hs
            yc = y0 + (2*iy-3)*0.5d0*hs
            zc = z0 + (2*iz-3)*0.5d0*hs
            call l3d_dmk_restrict(nmax,rmat,m,c,ix,iy,iz,
     1         c(m**3+1),work)
            call l3d_dmk_cube_order(m,c(m**3+1),tol,mc)
            call l3d_dmk_cube_copy(m,c(m**3+1),mc,work)
            do k = 1,mc**3
               c(m**3+k) = work(k)
            enddo
            nc = icnt(ich)
            j = istart(ich)
            call l3d_dmk_leaf_box(nmax,rmat,mc,c(m**3+1),xc,yc,
     1         zc,0.5d0*hs,0.5d0*tol,idep+1,maxdep,nc,tx(1,j),pt(j),
     2         idx(j),tsc(1,j),isc(j),jsc(j),work)
         endif
      enddo
      return
      end
c
c
c
      subroutine l3d_dmk_half_mats(n,rmat)
c
c  Matrices of order n of the restriction of a Chebyshev series on
c  [-1,1] to its halves: T_{k-1}((x-1)/2) and T_{k-1}((x+1)/2) are
c  sum_l rmat(l,k,1) T_{l-1}(x) and sum_l rmat(l,k,2) T_{l-1}(x).
c  Both are upper triangular, so the leading m by m block is the
c  matrix of order m.
c
c  Input arguments:
c    - n: integer
c        order of the matrices
c
c  Output arguments:
c    - rmat: real *8 (n,n,2)
c        the matrices of the lower half (rmat(:,:,1)) and of the upper
c        half (rmat(:,:,2))
c
      implicit none
      integer n
      real *8 rmat(n,n,2)
      integer i,j,k,ih
      real *8 pi,x,y,tx(n),ty(n),s

      pi = 4.0d0*datan(1.0d0)
      do ih = 1,2
         do k = 1,n
            do i = 1,n
               rmat(i,k,ih) = 0.0d0
            enddo
         enddo
         do j = 1,n
            x = dcos(pi*(j-0.5d0)/n)
            y = 0.5d0*(x + (2*ih-3))
            call drq_chebpols(x,n-1,tx)
            call drq_chebpols(y,n-1,ty)
            do k = 1,n
               do i = 1,n
                  rmat(i,k,ih) = rmat(i,k,ih) + tx(i)*ty(k)
               enddo
            enddo
         enddo
         do k = 1,n
            do i = 1,n
               s = 2.0d0/n
               if (i.eq.1) s = 1.0d0/n
               rmat(i,k,ih) = s*rmat(i,k,ih)
               if (i.gt.k) rmat(i,k,ih) = 0.0d0
            enddo
         enddo
      enddo
      return
      end
c
c
c
      subroutine l3d_dmk_cube_order(n,c,tol,m)
c
c  The smallest m such that the coefficients of c (order n) with an
c  index above m sum in absolute value to at most tol.
c
c  Input arguments:
c    - n: integer
c        order of c in each dimension
c    - c: real *8 (n,n,n)
c        the coefficients
c    - tol: real *8
c        tolerance on the sum of the dropped coefficients
c
c  Output arguments:
c    - m: integer
c        the order of the truncated series, 1 <= m <= n
c
      implicit none
      integer n,m
      real *8 c(n,n,n),tol
      integer i,j,k,r
      real *8 shell(n),tail,s

c     shell(r) is the sum over max(i,j,k) = r.  In each row (j,k) the
c     entries i <= max(j,k) fall in one shell and the others in shell i.
      do r = 1,n
         shell(r) = 0.0d0
      enddo
      do k = 1,n
         do j = 1,n
            r = max(j,k)
            s = 0.0d0
            do i = 1,r
               s = s + abs(c(i,j,k))
            enddo
            shell(r) = shell(r) + s
            do i = r+1,n
               shell(i) = shell(i) + abs(c(i,j,k))
            enddo
         enddo
      enddo
      m = n
      tail = 0.0d0
      do r = n,2,-1
         tail = tail + shell(r)
         if (tail.gt.tol) return
         m = r - 1
      enddo
      return
      end
c
c
c
      subroutine l3d_dmk_cube_copy(n,c,m,b)
c
c  Copy the leading m**3 block of c (order n) to b (order m).
c
c  Input arguments:
c    - n: integer
c        order of c in each dimension
c    - c: real *8 (n,n,n)
c        the coefficients
c    - m: integer
c        order of b in each dimension, m <= n
c
c  Output arguments:
c    - b: real *8 (m,m,m)
c        the coefficients c(1:m,1:m,1:m)
c
      implicit none
      integer n,m
      real *8 c(n,n,n),b(m,m,m)
      integer i,j,k

      do k = 1,m
         do j = 1,m
            do i = 1,m
               b(i,j,k) = c(i,j,k)
            enddo
         enddo
      enddo
      return
      end
c
c
c
      subroutine l3d_dmk_restrict(nmax,rmat,m,c,ix,iy,iz,cc,work)
c
c  The series cc of order m on the child (ix,iy,iz) of the box of the
c  series c (1 = lower half, 2 = upper half in each dimension), with
c  the matrices rmat (leading dimension nmax) of l3d_dmk_half_mats.
c  work holds m**3 values.
c
c  Input arguments:
c    - nmax: integer
c        leading dimension of rmat
c    - rmat: real *8 (nmax,nmax,2)
c        restriction matrices of l3d_dmk_half_mats, of order at
c        least m
c    - m: integer
c        order of the series in each dimension
c    - c: real *8 (m,m,m)
c        the series of the box
c    - ix: integer
c        half of the box in x: 1 lower, 2 upper
c    - iy: integer
c        half of the box in y: 1 lower, 2 upper
c    - iz: integer
c        half of the box in z: 1 lower, 2 upper
c
c  Input/output arguments:
c    - work: real *8 (m,m,m)
c        work array
c
c  Output arguments:
c    - cc: real *8 (m,m,m)
c        the series on the child
c
      implicit none
      integer nmax,m,ix,iy,iz
      real *8 rmat(nmax,nmax,2),c(m,m,m),cc(m,m,m),work(m,m,m)
      integer k

c     x: work(i',j,k) = sum_i R(i',i) c(i,j,k)
      call dgemm('n','n',m,m*m,m,1.0d0,rmat(1,1,ix),nmax,c,m,
     1   0.0d0,work,m)
c     y: cc(i',j',k) = sum_j work(i',j,k) R(j',j)
      do k = 1,m
         call dgemm('n','t',m,m,m,1.0d0,work(1,1,k),m,
     1      rmat(1,1,iy),nmax,0.0d0,cc(1,1,k),m)
      enddo
c     z: work(i',j',k') = sum_k cc(i',j',k) R(k',k)
      call dgemm('n','t',m*m,m,m,1.0d0,cc,m*m,rmat(1,1,iz),nmax,
     1   0.0d0,work,m*m)
      call dcopy_f77(m**3,work,1,cc,1)
      return
      end
c
c
c
      subroutine l3d_dmk_cheb_eval(m,c,x0,y0,z0,hs,nt,tx,pt)
c
c  Add to pt the Chebyshev series c of order m on the box with center
c  (x0,y0,z0) and half side hs at the targets tx, in chunks of nchunk
c  targets.
c
c  Input arguments:
c    - m: integer
c        order of the series in each dimension
c    - c: real *8 (m,m,m)
c        the coefficients
c    - x0: real *8
c        x-coordinate of the center of the box
c    - y0: real *8
c        y-coordinate of the center of the box
c    - z0: real *8
c        z-coordinate of the center of the box
c    - hs: real *8
c        half side of the box
c    - nt: integer
c        number of targets
c    - tx: real *8 (3,nt)
c        the targets
c
c  Input/output arguments:
c    - pt: real *8 (nt)
c        incremented by the series at the targets
c
      implicit none
      integer m,nt
      real *8 c(m,m,m),x0,y0,z0,hs,tx(3,nt),pt(nt)
      integer nchunk
      parameter (nchunk = 128)
      integer i,j,k,i0,nc
      real *8 sc,pp,qq
      real *8, allocatable :: px(:,:),py(:,:),pz(:,:),tmp(:,:,:)

      nc = min(nchunk,nt)
      allocate(px(m,nc),py(m,nc),pz(m,nc),tmp(m,m,nc))
      sc = 1.0d0/hs
      do i0 = 1,nt,nchunk
         nc = min(nchunk,nt-i0+1)
         do i = 1,nc
            call drq_chebpols((tx(1,i0+i-1)-x0)*sc,m-1,px(1,i))
            call drq_chebpols((tx(2,i0+i-1)-y0)*sc,m-1,py(1,i))
            call drq_chebpols((tx(3,i0+i-1)-z0)*sc,m-1,pz(1,i))
         enddo
         call dgemm('n','n',m*m,nc,m,1.0d0,c,m*m,pz,m,0.0d0,tmp,m*m)
         do k = 1,nc
            pp = 0.0d0
            do j = 1,m
               qq = 0.0d0
               do i = 1,m
                  qq = qq + tmp(i,j,k)*px(i,k)
               enddo
               pp = pp + qq*py(j,k)
            enddo
            pt(i0+k-1) = pt(i0+k-1) + pp
         enddo
      enddo
      deallocate(px,py,pz,tmp)
      return
      end
