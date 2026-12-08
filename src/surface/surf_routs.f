c
c  This file contains utilities for the fmm3dbie surface arrays
c  (norders, ixyzs, iptype, srcvals, srccoefs) of triangular patches
c  with Vioreanu-Rokhlin nodes (iptype = 1): the Koornwinder
c  coefficients of srcvals, the derivatives and normals of the
c  interpolant of the nodes, and the corners, centroids and bounding
c  radii of the patches.
c
c  User-callable routines:
c    - drq_srccoefs: Koornwinder coefficients srccoefs of srcvals
c    - drq_patch_corners: corners of the patches
c    - drq_centroid_rads: centroids of the corners and radii of the
c        balls about them that contain the corners
c    - drq_mesh_size: mean patch diameter h of a mesh
c
c  Internal routines:
c    - drq_interp_derivs: derivatives and normals of the interpolant
c        of the nodes
c    - drq_bound_rads: enlarge the radii of balls so that they contain
c        the patches
c    - drq_near_rads: radii of the balls that contain the points near
c        the patches
c
      subroutine drq_srccoefs(npatches,norders,ixyzs,
     1     iptype,npts,srcvals,srccoefs,ier)
c
c  The Koornwinder coefficients srccoefs of srcvals(1:9,*) (the nodes
c  and the derivatives dx/du and dx/dv) on each patch, as in fmm3dbie's
c  surf_vals_to_coefs: on patch i, srccoefs(:,ixyzs(i)+k-1) is the
c  coefficient of the k-th orthonormal Koornwinder polynomial in the
c  interpolant of the values at the nodes of the patch.
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - norders: integer *8 (npatches)
c        order of each patch
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, must be 1 (triangle with Vioreanu-Rokhlin nodes)
c    - npts: integer *8
c        number of nodes
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node
c
c  Output arguments:
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of srcvals(1:9,*) on each patch
c    - ier: integer *8
c        error code: 0 on success, 12 if a patch has iptype /= 1, 16
c        if patch i does not have (norders(i)+1)*(norders(i)+2)/2
c        nodes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,npts,ier
      integer *8 norders(npatches),ixyzs(npatches+1),iptype(npatches)
      real *8 srcvals(12,npts),srccoefs(9,npts)
      real *8, allocatable :: uvs(:,:),umat(:,:)

      ier = 0
      do ipatch = 1,npatches
         if (iptype(ipatch).ne.1) then
            ier = 12
            return
         endif
         norder = norders(ipatch)
         npols = (norder+1)*(norder+2)/2
         if (ixyzs(ipatch+1)-ixyzs(ipatch).ne.npols) then
            ier = 16
            return
         endif
         allocate(uvs(2,npols),umat(npols,npols))
         call drq_vr_nodes(norder,npols,uvs)
         call drq_koorn_vals2coefs(norder,npols,uvs,umat)
         istart = ixyzs(ipatch)
         do m = 1,9
            do k = 1,npols
               val = 0.0d0
               do j = 1,npols
                  val = val + umat(k,j)*srcvals(m,istart+j-1)
               enddo
               srccoefs(m,istart+k-1) = val
            enddo
         enddo
         deallocate(uvs,umat)
      enddo

      return
      end

C
C
C
      subroutine drq_interp_derivs(npatches,norders,
     1     ixyzs,iptype,npts,srcvals,nflip,rnmax,rnmean,ier)
c
c  Replace the derivatives and normals in srcvals by those of the
c  interpolant of the nodes srcvals(1:3,*) on each patch:
c  srcvals(4:6,*) and srcvals(7:9,*) become dx/du and dx/dv of the
c  interpolant, and srcvals(10:12,*) the unit vector along
c  dx/du x dx/dv.  At a node where this vector points against the old
c  normal, dx/dv is negated, and the normal with it.
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - norders: integer *8 (npatches)
c        order of each patch
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, must be 1 (triangle with Vioreanu-Rokhlin nodes)
c    - npts: integer *8
c        number of nodes
c
c  Input/output arguments:
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node; rows 4:12
c        are replaced as described above
c
c  Output arguments:
c    - nflip: integer *8
c        number of nodes at which dx/dv was negated
c    - rnmax: real *8
c        largest change |n_new - n_old| of the unit normal
c    - rnmean: real *8
c        mean change of the unit normal over the npts nodes
c    - ier: integer *8
c        error code: 0 on success, 12 if a patch has iptype /= 1, 16
c        if patch i does not have (norders(i)+1)*(norders(i)+2)/2
c        nodes, 20 if dx/du x dx/dv vanishes at a node
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,npts,nflip,ier
      integer *8 norders(npatches),ixyzs(npatches+1),iptype(npatches)
      real *8 srcvals(12,npts),rnmax,rnmean
      real *8, allocatable :: uvs(:,:),umat(:,:),pols(:)
      real *8, allocatable :: ders(:,:),cpos(:,:),duv(:,:,:)
      real *8 du(3),dv(3),cr(3),oldn(3),newn(3)

      ier = 0
      nflip = 0
      rnmax = 0.0d0
      rnmean = 0.0d0

      do ipatch = 1,npatches
         if (iptype(ipatch).ne.1) then
            ier = 12
            return
         endif
         norder = norders(ipatch)
         npols = (norder+1)*(norder+2)/2
         if (ixyzs(ipatch+1)-ixyzs(ipatch).ne.npols) then
            ier = 16
            return
         endif
         allocate(uvs(2,npols),umat(npols,npols),pols(npols))
         allocate(ders(2,npols),cpos(npols,3),duv(2,3,npols))
         call drq_vr_nodes(norder,npols,uvs)
         call drq_koorn_vals2coefs(norder,npols,uvs,umat)
         istart = ixyzs(ipatch)
         do m = 1,3
            do k = 1,npols
               cpos(k,m) = 0.0d0
               do j = 1,npols
                  cpos(k,m) = cpos(k,m)
     1               + umat(k,j)*srcvals(m,istart+j-1)
               enddo
            enddo
         enddo

         do inode = 1,npols
            call drq_koorn_ders(uvs(1,inode),norder,npols,pols,ders)
            do m = 1,3
               du(m) = 0.0d0
               dv(m) = 0.0d0
               do k = 1,npols
                  du(m) = du(m) + cpos(k,m)*ders(1,k)
                  dv(m) = dv(m) + cpos(k,m)*ders(2,k)
               enddo
               duv(1,m,inode) = du(m)
               duv(2,m,inode) = dv(m)
            enddo
         enddo

         do inode = 1,npols
            ipt = istart + inode - 1
            do m = 1,3
               du(m) = duv(1,m,inode)
               dv(m) = duv(2,m,inode)
               oldn(m) = srcvals(9+m,ipt)
            enddo
            call drq_cross_prod3d(du,dv,cr)
            ds = dsqrt(cr(1)*cr(1)+cr(2)*cr(2)+cr(3)*cr(3))
            if (ds.le.0.0d0) then
               ier = 20
               deallocate(uvs,umat,pols,ders,cpos,duv)
               return
            endif
            dotn = oldn(1)*cr(1) + oldn(2)*cr(2) + oldn(3)*cr(3)
            if (dotn.lt.0.0d0) then
               nflip = nflip + 1
               do m = 1,3
                  dv(m) = -dv(m)
                  duv(2,m,inode) = dv(m)
               enddo
               call drq_cross_prod3d(du,dv,cr)
               ds = dsqrt(cr(1)*cr(1)+cr(2)*cr(2)+cr(3)*cr(3))
            endif
            do m = 1,3
               newn(m) = cr(m)/ds
               srcvals(3+m,ipt) = du(m)
               srcvals(6+m,ipt) = dv(m)
               srcvals(9+m,ipt) = newn(m)
            enddo
            dn = 0.0d0
            do m = 1,3
               dn = dn + (newn(m)-oldn(m))*(newn(m)-oldn(m))
            enddo
            dn = dsqrt(dn)
            rnmax = max(rnmax,dn)
            rnmean = rnmean + dn
         enddo

         deallocate(uvs,umat,pols,ders,cpos,duv)
      enddo
      rnmean = rnmean/dble(npts)

      return
      end

C
C
C
      subroutine drq_patch_corners(npatches,norders,
     1     ixyzs,iptype,npts,srcvals,corner_xyz,ier)
c
c  The corners of each patch: the interpolant of the nodes
c  srcvals(1:3,*) of the patch at the vertices (0,0), (1,0) and (0,1)
c  of the reference triangle.
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - norders: integer *8 (npatches)
c        order of each patch
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, must be 1 (triangle with Vioreanu-Rokhlin nodes)
c    - npts: integer *8
c        number of nodes
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node
c
c  Output arguments:
c    - corner_xyz: real *8 (3,3,npatches)
c        corner_xyz(:,j,i) is corner j of patch i
c    - ier: integer *8
c        error code: 0 on success, 12 if a patch has iptype /= 1, 16
c        if patch i does not have (norders(i)+1)*(norders(i)+2)/2
c        nodes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,npts,ier
      integer *8 norders(npatches),ixyzs(npatches+1),iptype(npatches)
      real *8 srcvals(12,npts),corner_xyz(3,3,npatches)
      real *8 uv(2,3)
      real *8, allocatable :: uvs(:,:),umat(:,:),pols(:)

      ier = 0
      uv(1,1) = 0.0d0
      uv(2,1) = 0.0d0
      uv(1,2) = 1.0d0
      uv(2,2) = 0.0d0
      uv(1,3) = 0.0d0
      uv(2,3) = 1.0d0

      do ipatch = 1,npatches
         if (iptype(ipatch).ne.1) then
            ier = 12
            return
         endif
         norder = norders(ipatch)
         npols = (norder+1)*(norder+2)/2
         if (ixyzs(ipatch+1)-ixyzs(ipatch).ne.npols) then
            ier = 16
            return
         endif
         allocate(uvs(2,npols),umat(npols,npols),pols(npols))
         call drq_vr_nodes(norder,npols,uvs)
         call drq_koorn_vals2coefs(norder,npols,uvs,umat)
         istart = ixyzs(ipatch)
         do ic = 1,3
            call drq_koorn_pols(uv(1,ic),norder,npols0,pols)
            do m = 1,3
               corner_xyz(m,ic,ipatch) = 0.0d0
               do j = 1,npols
                  val = 0.0d0
                  do l = 1,npols
                     val = val + pols(l)*umat(l,j)
                  enddo
                  corner_xyz(m,ic,ipatch) =
     1               corner_xyz(m,ic,ipatch)
     2               + val*srcvals(m,istart+j-1)
               enddo
            enddo
         enddo
         deallocate(uvs,umat,pols)
      enddo

      return
      end

C
C
C
      subroutine drq_centroid_rads(npatches,corner_xyz,
     1     cms,rads,ier)
c
c  The centroid cms of the three corners of each patch, and the
c  largest distance rads from cms to a corner.
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - corner_xyz: real *8 (3,3,npatches)
c        corners of the patches (drq_patch_corners)
c
c  Output arguments:
c    - cms: real *8 (3,npatches)
c        centroids of the corners
c    - rads: real *8 (npatches)
c        largest distance from cms to a corner of the patch
c    - ier: integer *8
c        error code: 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,ier
      real *8 corner_xyz(3,3,npatches),cms(3,npatches)
      real *8 rads(npatches)

      ier = 0
      do ipatch = 1,npatches
         do m = 1,3
            cms(m,ipatch) = (corner_xyz(m,1,ipatch)
     1         + corner_xyz(m,2,ipatch)
     2         + corner_xyz(m,3,ipatch))/3.0d0
         enddo
         rads(ipatch) = 0.0d0
         do ic = 1,3
            dx = corner_xyz(1,ic,ipatch) - cms(1,ipatch)
            dy = corner_xyz(2,ic,ipatch) - cms(2,ipatch)
            dz = corner_xyz(3,ic,ipatch) - cms(3,ipatch)
            rr = dsqrt(dx*dx + dy*dy + dz*dz)
            if (rr.gt.rads(ipatch)) rads(ipatch) = rr
         enddo
      enddo

      return
      end
C
C
C
      subroutine drq_mesh_size(npatches,norders,ixyzs,iptype,
     1     npts,srcvals,ilevs,h,ier)
c
c  The mean patch diameter h of a mesh: twice the largest distance from
c  a corner of a patch to the centroid of its corners, times 2**ilevs(j)
c  for patch j, averaged over the patches.  On an adaptive mesh, h is
c  the size of the patches of level 0.  The cutoff of the patches of
c  level 0 is delta_0 = eta*h (see drq_params).
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - norders: integer *8 (npatches)
c        order of discretization of each patch
c    - ixyzs: integer *8 (npatches+1)
c        location in srcvals of the first node of each patch
c    - iptype: integer *8 (npatches)
c        type of each patch, must be 1
c    - npts: integer *8
c        number of surface nodes
c    - srcvals: real *8 (12,npts)
c        the surface nodes, their tangents and unit normals
c    - ilevs: integer *8 (npatches)
c        level of each patch
c
c  Output arguments:
c    - h: real *8
c        mean patch diameter
c    - ier: integer *8
c        error code: 0 on success, otherwise that of drq_patch_corners
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,npts,ier
      integer *8 norders(npatches),ixyzs(npatches+1)
      integer *8 iptype(npatches),ilevs(npatches)
      real *8 srcvals(12,npts),h
      real *8, allocatable :: cxyz(:,:,:),cms(:,:),rads(:)

      allocate(cxyz(3,3,npatches),cms(3,npatches),rads(npatches))
      call drq_patch_corners(npatches,norders,ixyzs,iptype,npts,
     1   srcvals,cxyz,ier)
      if (ier.ne.0) return
      call drq_centroid_rads(npatches,cxyz,cms,rads,ier)
      h = 0
      do j = 1,npatches
         h = h + 2*rads(j)*2.0d0**ilevs(j)
      enddo
      h = h/npatches

      return
      end

C
C
C
      subroutine drq_bound_rads(npatches,norders,
     1     ixyzs,iptype,npts,srccoefs,cms,rads,ier)
c
c  Enlarge rads so that the ball of radius rads(i) about cms(:,i)
c  contains patch i: rads(i) becomes the largest of its input value
c  and the distances from cms(:,i) to the points of the patch at the
c  Vioreanu-Rokhlin nodes of order min(norders(i)+3,20), and then
c  1.01*rads(i) + 1.0d-13.
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - norders: integer *8 (npatches)
c        order of each patch
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, must be 1 (triangle with Vioreanu-Rokhlin nodes)
c    - npts: integer *8
c        number of nodes
c    - srccoefs: real *8 (9,npts)
c        Koornwinder coefficients of the nodes and derivatives
c        (drq_srccoefs)
c    - cms: real *8 (3,npatches)
c        centers of the balls
c
c  Input/output arguments:
c    - rads: real *8 (npatches)
c        radii of the balls, enlarged as described above
c
c  Output arguments:
c    - ier: integer *8
c        error code: 0 on success, 12 if a patch has iptype /= 1, 16
c        if patch i does not have (norders(i)+1)*(norders(i)+2)/2
c        nodes
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,npts,ier
      integer *8 norders(npatches),ixyzs(npatches+1),iptype(npatches)
      real *8 srccoefs(9,npts),cms(3,npatches),rads(npatches)
      real *8, allocatable :: uvs(:,:),pols(:)
      real *8 x(3)

      ier = 0
      do ipatch = 1,npatches
         if (iptype(ipatch).ne.1) then
            ier = 12
            return
         endif
         norder = norders(ipatch)
         npols = (norder+1)*(norder+2)/2
         if (ixyzs(ipatch+1)-ixyzs(ipatch).ne.npols) then
            ier = 16
            return
         endif

         korder = min(norder + 3, 20_8)
         kpols = (korder+1)*(korder+2)/2
         allocate(uvs(2,kpols),pols(npols))
         call drq_vr_nodes(korder,kpols,uvs)
         istart = ixyzs(ipatch)
         do inode = 1,kpols
            call drq_koorn_pols(uvs(1,inode),norder,npols0,pols)
            do m = 1,3
               x(m) = 0.0d0
               do k = 1,npols
                  x(m) = x(m) + srccoefs(m,istart+k-1)*pols(k)
               enddo
            enddo
            dx = x(1) - cms(1,ipatch)
            dy = x(2) - cms(2,ipatch)
            dz = x(3) - cms(3,ipatch)
            rr = dsqrt(dx*dx + dy*dy + dz*dz)
            if (rr.gt.rads(ipatch)) rads(ipatch) = rr
         enddo
         rads(ipatch) = 1.01d0*rads(ipatch) + 1.0d-13
         deallocate(uvs,pols)
      enddo

      return
      end

C
C
C
      subroutine drq_near_rads(npatches,rads,delta0,
     1     smax,rad_near,ier)
c
c  The radii rad_near = rads + smax*delta0.  If the ball of radius
c  rads(i) contains patch i, the ball of radius rad_near(i) about the
c  same center contains the points within smax*delta0 of the patch,
c  where smax*delta0 is the radius of the local part (drq_smax
c  gives smax).
c
c  Input arguments:
c    - npatches: integer *8
c        number of patches
c    - rads: real *8 (npatches)
c        radii of the balls that contain the patches (drq_bound_rads)
c    - delta0: real *8
c        cutoff delta_0 of the patches of level 0
c    - smax: real *8
c        radius of the local part in units of delta0
c
c  Output arguments:
c    - rad_near: real *8 (npatches)
c        rads + smax*delta0
c    - ier: integer *8
c        error code: 0 on success, 4 if delta0 <= 0 or smax <= 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,ier
      real *8 rads(npatches),rad_near(npatches)
      real *8 delta0,smax

      ier = 0
      if (delta0.le.0.0d0 .or. smax.le.0.0d0) then
         ier = 4
         return
      endif
      do i = 1,npatches
         rad_near(i) = rads(i) + smax*delta0
      enddo

      return
      end
