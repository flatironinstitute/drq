c
c  This file contains mesh builders for three test surfaces: an
c  ellipsoid, the star-shaped torus of fmm3dbie's get_startorus_npat,
c  and the stellarator of fmm3dbie's get_stellarator_npat.  Every patch
c  is a flat triangle in the parameter space of the surface, mapped by
c  the chart of the surface and sampled at the Vioreanu-Rokhlin nodes
c  of order norder (iptype = 1).  The builders return srcvals(12,npts)
c  (point, dx/du, dx/dv, unit outward normal) and the smooth quadrature
c  weights qwts(npts); drq_srccoefs gives srccoefs.  The sphere is in
c  sphere_mesh.f.
c
c  User-callable routines:
c    - drq_ellipsoid_mem, drq_ellipsoid: mesh of an ellipsoid (the
c        cube projected radially, 12*na**2 patches)
c    - drq_startorus_mem, drq_startorus: mesh of a star-shaped torus
c        (2*nuv(1)*nuv(2) patches)
c    - drq_stellarator_mem, drq_stellarator: mesh of the stellarator
c        (parameter rectangles, the elongated ones bisected, two
c        triangles each)
c
c  Internal routines:
c    - drq_stell_nrect: number of parameter rectangles of the
c        stellarator after the bisections
c    - drq_stell_skel: parameter triangles of the stellarator
c    - drq_stell_add_rect: appends the two triangles of a rectangle
c    - drq_stell_split: direction in which a rectangle is bisected
c    - drq_lege_outer: outermost zeros of a Legendre polynomial
c    - drq_lege_pder: Legendre polynomial and its derivative
c    - drq_stell_eval: point and derivatives on a stellarator patch
c    - drq_stell_chart: chart of the stellarator
c    - drq_startorus_skel: parameter triangles of the star-shaped torus
c    - drq_startorus_eval: point and derivatives on a star-torus patch
c    - drq_startorus_chart: chart of the star-shaped torus
c
      subroutine drq_ellipsoid_mem(na,norder,npatches,npts)
c
c  The numbers of patches and nodes of the mesh of an ellipsoid built
c  by drq_ellipsoid.
c
c  Input arguments:
c    - na: integer *8
c        number of squares along each edge of the cube
c    - norder: integer *8
c        order of the patches
c
c  Output arguments:
c    - npatches: integer *8
c        number of patches, 12*na**2
c    - npts: integer *8
c        number of nodes, npatches*(norder+1)*(norder+2)/2
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 na,norder,npatches,npts

      npatches = 12*na*na
      npts = npatches*(norder+1)*(norder+2)/2

      return
      end

C
C
C
      subroutine drq_ellipsoid(abc,na,c0,norder,npatches,
     1     npts,norders,ixyzs,iptype,srcvals,qwts,ier)
c
c  Mesh of the ellipsoid with semi-axes abc and center c0,
c
c    ((x-c0(1))/abc(1))**2 + ((y-c0(2))/abc(2))**2
c      + ((z-c0(3))/abc(3))**2 = 1.
c
c  Each face of the cube [-h,h]**3, h = 1/sqrt(3), is divided into
c  na x na squares and each square into two triangles; a point q of a
c  triangle is mapped to c0 + abc*q/|q| (componentwise product).  This
c  gives 12*na**2 patches of order norder, with the nodes, normals and
c  weights described at the top of this file.  Call drq_ellipsoid_mem
c  first for npatches and npts.
c
c  Input arguments:
c    - abc: real *8 (3)
c        semi-axes along x, y and z
c    - na: integer *8
c        number of squares along each edge of the cube
c    - c0: real *8 (3)
c        center
c    - norder: integer *8
c        order of the patches, 0 <= norder <= 20
c    - npatches: integer *8
c        number of patches, 12*na**2
c    - npts: integer *8
c        number of nodes, npatches*(norder+1)*(norder+2)/2
c
c  Output arguments:
c    - norders: integer *8 (npatches)
c        order of each patch, norder
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, 1 (triangle with Vioreanu-Rokhlin nodes)
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node
c    - qwts: real *8 (npts)
c        smooth quadrature weights
c    - ier: integer *8
c        error code: 0 on success, 4 if a semi-axis is not positive,
c        na <= 0, norder < 0 or norder > 20, 8 if npatches or npts is
c        not as above
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 na,norder,npatches,npts,ier
      integer *8 norders(npatches),ixyzs(npatches+1)
      integer *8 iptype(npatches)
      real *8 abc(3),c0(3),srcvals(12,npts),qwts(npts)
      real *8, allocatable :: triaskel(:,:,:)
      real *8, allocatable :: uvs(:,:),wts(:)
      real *8 dxyzduv(3,2),tmp(3),p4(1)

      ier = 0
      if (abc(1).le.0.0d0 .or. abc(2).le.0.0d0
     1     .or. abc(3).le.0.0d0 .or. na.le.0
     2     .or. norder.lt.0 .or. norder.gt.20) then
         ier = 4
         return
      endif
      npols = (norder+1)*(norder+2)/2
      if (npatches.ne.12*na*na .or. npts.ne.npatches*npols) then
         ier = 8
         return
      endif

      allocate(triaskel(3,3,npatches))
      allocate(uvs(2,npols),wts(npols))

      call drq_vr_nodes_wts(norder,npols,uvs,wts)
      h = 1.0d0/dsqrt(3.0d0)
      call drq_cuboid_skel(h,h,h,na,na,na,
     1     npatches,triaskel)
      p4(1) = 0.0d0

      do ipatch = 1,npatches
         norders(ipatch) = norder
         iptype(ipatch) = 1
         ixyzs(ipatch) = (ipatch-1)*npols + 1
         do inode = 1,npols
            ipt = ixyzs(ipatch) + inode - 1
            call drq_ellipsoid_eval(ipatch,uvs(1,inode),
     1         uvs(2,inode),srcvals(1,ipt),dxyzduv,triaskel,
     2         abc,c0,p4)
            srcvals(4,ipt) = dxyzduv(1,1)
            srcvals(5,ipt) = dxyzduv(2,1)
            srcvals(6,ipt) = dxyzduv(3,1)
            srcvals(7,ipt) = dxyzduv(1,2)
            srcvals(8,ipt) = dxyzduv(2,2)
            srcvals(9,ipt) = dxyzduv(3,2)
            call drq_cross_prod3d(srcvals(4,ipt),
     1         srcvals(7,ipt),tmp)
            ds = dsqrt(tmp(1)**2 + tmp(2)**2 + tmp(3)**2)
            srcvals(10,ipt) = tmp(1)/ds
            srcvals(11,ipt) = tmp(2)/ds
            srcvals(12,ipt) = tmp(3)/ds
            qwts(ipt) = ds*wts(inode)
         enddo
      enddo
      ixyzs(npatches+1) = npts + 1

      deallocate(triaskel,uvs,wts)
      return
      end

C
C
C
      subroutine drq_startorus_mem(nuv,norder,npatches,npts)
c
c  The numbers of patches and nodes of the mesh of a star-shaped torus
c  built by drq_startorus.
c
c  Input arguments:
c    - nuv: integer *8 (2)
c        numbers of intervals in the poloidal and the toroidal angle
c    - norder: integer *8
c        order of the patches
c
c  Output arguments:
c    - npatches: integer *8
c        number of patches, 2*nuv(1)*nuv(2)
c    - npts: integer *8
c        number of nodes, npatches*(norder+1)*(norder+2)/2
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nuv(2),norder,npatches,npts

      npatches = 2*nuv(1)*nuv(2)
      npts = npatches*(norder+1)*(norder+2)/2

      return
      end

C
C
C
      subroutine drq_startorus(radii,nosc,scales,nuv,
     1     norder,npatches,npts,norders,ixyzs,iptype,srcvals,
     2     qwts,ier)
c
c  Mesh of the star-shaped torus of fmm3dbie's get_startorus_npat,
c
c    x = scales(1)*rho(s)*cos(t),  y = scales(2)*rho(s)*sin(t),
c    z = scales(3)*r(s)*sin(s),
c    rho(s) = radii(1) + r(s)*cos(s),
c    r(s) = radii(2) + radii(3)*cos(nosc*s),
c
c  with s the poloidal and t the toroidal angle.  The parameter square
c  [0,2*pi]**2 is divided into nuv(1) intervals in s and nuv(2) in t,
c  and each rectangle into two triangles (drq_startorus_skel).  This
c  gives 2*nuv(1)*nuv(2) patches of order norder, with the nodes,
c  normals and weights described at the top of this file.  Call
c  drq_startorus_mem first for npatches and npts.
c
c  Input arguments:
c    - radii: real *8 (3)
c        major radius, minor radius, and amplitude of the oscillation
c        of the minor radius
c    - nosc: integer *8
c        number of oscillations of the minor radius
c    - scales: real *8 (3)
c        scale factors of x, y and z
c    - nuv: integer *8 (2)
c        numbers of intervals in s and t
c    - norder: integer *8
c        order of the patches, 0 <= norder <= 20
c    - npatches: integer *8
c        number of patches, 2*nuv(1)*nuv(2)
c    - npts: integer *8
c        number of nodes, npatches*(norder+1)*(norder+2)/2
c
c  Output arguments:
c    - norders: integer *8 (npatches)
c        order of each patch, norder
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, 1 (triangle with Vioreanu-Rokhlin nodes)
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node
c    - qwts: real *8 (npts)
c        smooth quadrature weights
c    - ier: integer *8
c        error code: 0 on success, 4 if nuv(1) <= 0, nuv(2) <= 0,
c        norder < 0 or norder > 20, 8 if npatches or npts is not as
c        above
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nosc,nuv(2),norder,npatches,npts,ier
      integer *8 norders(npatches),ixyzs(npatches+1)
      integer *8 iptype(npatches)
      real *8 radii(3),scales(3),srcvals(12,npts),qwts(npts)
      real *8, allocatable :: triaskel(:,:,:)
      real *8, allocatable :: uvs(:,:),wts(:)
      real *8 dxyzduv(3,2),tmp(3)

      ier = 0
      if (nuv(1).le.0 .or. nuv(2).le.0 .or. norder.lt.0 .or.
     1   norder.gt.20) then
         ier = 4
         return
      endif
      npols = (norder+1)*(norder+2)/2
      if (npatches.ne.2*nuv(1)*nuv(2)
     1     .or. npts.ne.npatches*npols) then
         ier = 8
         return
      endif

      allocate(triaskel(3,3,npatches))
      allocate(uvs(2,npols),wts(npols))
      call drq_vr_nodes_wts(norder,npols,uvs,wts)
      call drq_startorus_skel(nuv,npatches,triaskel)

      do ipatch = 1,npatches
         norders(ipatch) = norder
         iptype(ipatch) = 1
         ixyzs(ipatch) = (ipatch-1)*npols + 1
         do inode = 1,npols
            ipt = ixyzs(ipatch) + inode - 1
            call drq_startorus_eval(ipatch,uvs(1,inode),
     1         uvs(2,inode),srcvals(1,ipt),dxyzduv,triaskel,
     2         radii,scales,nosc)
            srcvals(4,ipt) = dxyzduv(1,1)
            srcvals(5,ipt) = dxyzduv(2,1)
            srcvals(6,ipt) = dxyzduv(3,1)
            srcvals(7,ipt) = dxyzduv(1,2)
            srcvals(8,ipt) = dxyzduv(2,2)
            srcvals(9,ipt) = dxyzduv(3,2)
            call drq_cross_prod3d(srcvals(4,ipt),
     1         srcvals(7,ipt),tmp)
            ds = dsqrt(tmp(1)**2 + tmp(2)**2 + tmp(3)**2)
            srcvals(10,ipt) = tmp(1)/ds
            srcvals(11,ipt) = tmp(2)/ds
            srcvals(12,ipt) = tmp(3)/ds
            qwts(ipt) = ds*wts(inode)
         enddo
      enddo
      ixyzs(npatches+1) = npts + 1

      deallocate(triaskel,uvs,wts)
      return
      end

C
C
C
      subroutine drq_stellarator_mem(nuv,norder,npatches,
     1     npts)
c
c  The numbers of patches and nodes of the mesh of the stellarator
c  built by drq_stellarator.  npatches = npts = 0 if nuv(1) <= 0,
c  nuv(2) <= 0 or norder < 0.
c
c  Input arguments:
c    - nuv: integer *8 (2)
c        numbers of intervals in the poloidal and the toroidal angle
c    - norder: integer *8
c        order of the patches
c
c  Output arguments:
c    - npatches: integer *8
c        number of patches, twice the number of parameter rectangles
c    - npts: integer *8
c        number of nodes, npatches*(norder+1)*(norder+2)/2
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nuv(2),norder,npatches,npts

      call drq_stell_nrect(nuv,norder,nrect,ier)
      if (ier.ne.0) then
         npatches = 0
         npts = 0
         return
      endif
      npatches = 2*nrect
      npts = npatches*(norder+1)*(norder+2)/2

      return
      end

C
C
C
      subroutine drq_stellarator(nuv,norder,npatches,npts,
     1     norders,ixyzs,iptype,srcvals,qwts,ier)
c
c  Mesh of the stellarator of fmm3dbie's get_stellarator_npat,
c
c    x = r*cos(theta),  y = r*sin(theta),
c    r = 4.5 + 0.75*cos(phi) + 0.11*cos(2*phi) + 0.17*cos(2*phi-theta)
c          + 0.07*cos(phi+theta) - 0.45*cos(theta-phi),
c    z = 1.25*sin(phi) + 0.11*sin(2*phi) + 0.17*sin(2*phi-theta)
c          + 0.07*sin(phi+theta) - 0.45*sin(theta-phi),
c
c  with theta the toroidal and phi the poloidal angle.  The parameter
c  plane is divided into nuv(1) intervals in phi and nuv(2) in theta,
c  centered at the multiples of 2*pi/nuv(1) and 2*pi/nuv(2).  A
c  rectangle whose image is more than 1.65 times longer in one
c  direction than in the other is bisected in that direction (the
c  lengths are measured between the images of the outermost zeros of
c  the Legendre polynomial of degree norder+1), and each rectangle
c  gives two triangles.  The patches have order norder, with the
c  nodes, normals and weights described at the top of this file.  Call
c  drq_stellarator_mem first for npatches and npts.
c
c  Input arguments:
c    - nuv: integer *8 (2)
c        numbers of intervals in phi and theta
c    - norder: integer *8
c        order of the patches, 0 <= norder <= 20
c    - npatches: integer *8
c        number of patches (drq_stellarator_mem)
c    - npts: integer *8
c        number of nodes, npatches*(norder+1)*(norder+2)/2
c
c  Output arguments:
c    - norders: integer *8 (npatches)
c        order of each patch, norder
c    - ixyzs: integer *8 (npatches+1)
c        patch i has the nodes ixyzs(i),...,ixyzs(i+1)-1
c    - iptype: integer *8 (npatches)
c        patch type, 1 (triangle with Vioreanu-Rokhlin nodes)
c    - srcvals: real *8 (12,npts)
c        node, dx/du, dx/dv and unit normal at each node
c    - qwts: real *8 (npts)
c        smooth quadrature weights
c    - ier: integer *8
c        error code: 0 on success, 4 if nuv(1) <= 0, nuv(2) <= 0,
c        norder < 0 or norder > 20, 8 if npatches or npts is not as
c        given by drq_stellarator_mem (8 or 12 also if the parameter
c        triangles do not number npatches, which cannot happen then)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nuv(2),norder,npatches,npts,ier
      integer *8 norders(npatches),ixyzs(npatches+1)
      integer *8 iptype(npatches)
      real *8 srcvals(12,npts),qwts(npts)
      real *8, allocatable :: triaskel(:,:,:)
      real *8, allocatable :: uvs(:,:),wts(:)
      real *8 dxyzduv(3,2),tmp(3)

      ier = 0
      if (norder.gt.20) then
         ier = 4
         return
      endif
      npols = (norder+1)*(norder+2)/2
      call drq_stell_nrect(nuv,norder,nrect,ier)
      if (ier.ne.0) return
      if (npatches.ne.2*nrect .or. npts.ne.npatches*npols) then
         ier = 8
         return
      endif

      allocate(triaskel(3,3,npatches))
      allocate(uvs(2,npols),wts(npols))
      call drq_vr_nodes_wts(norder,npols,uvs,wts)
      call drq_stell_skel(nuv,norder,npatches,
     1   triaskel,ier)
      if (ier.ne.0) then
         deallocate(triaskel,uvs,wts)
         return
      endif

      do ipatch = 1,npatches
         norders(ipatch) = norder
         iptype(ipatch) = 1
         ixyzs(ipatch) = (ipatch-1)*npols + 1
         do inode = 1,npols
            ipt = ixyzs(ipatch) + inode - 1
            call drq_stell_eval(ipatch,uvs(1,inode),
     1         uvs(2,inode),srcvals(1,ipt),dxyzduv,triaskel)
            srcvals(4,ipt) = dxyzduv(1,1)
            srcvals(5,ipt) = dxyzduv(2,1)
            srcvals(6,ipt) = dxyzduv(3,1)
            srcvals(7,ipt) = dxyzduv(1,2)
            srcvals(8,ipt) = dxyzduv(2,2)
            srcvals(9,ipt) = dxyzduv(3,2)
            call drq_cross_prod3d(srcvals(4,ipt),
     1         srcvals(7,ipt),tmp)
            ds = dsqrt(tmp(1)**2 + tmp(2)**2 + tmp(3)**2)
            srcvals(10,ipt) = tmp(1)/ds
            srcvals(11,ipt) = tmp(2)/ds
            srcvals(12,ipt) = tmp(3)/ds
            qwts(ipt) = ds*wts(inode)
         enddo
      enddo
      ixyzs(npatches+1) = npts + 1

      deallocate(triaskel,uvs,wts)
      return
      end

C
C
C
      subroutine drq_stell_nrect(nuv,norder,nrect,ier)
c
c  The number of parameter rectangles of the stellarator mesh after the
c  bisections (see drq_stellarator).
c
c  Input arguments:
c    - nuv: integer *8 (2)
c        numbers of intervals in phi and theta
c    - norder: integer *8
c        order of the patches
c
c  Output arguments:
c    - nrect: integer *8
c        number of rectangles
c    - ier: integer *8
c        error code: 0 on success, 4 if nuv(1) <= 0, nuv(2) <= 0 or
c        norder < 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nuv(2),norder,nrect,ier

      ier = 0
      nrect = 0
      if (nuv(1).le.0 .or. nuv(2).le.0 .or. norder.lt.0) then
         ier = 4
         return
      endif
      do ip = 1,nuv(1)
         do it = 1,nuv(2)
            call drq_stell_split(nuv,norder,ip,it,
     1         idir,ier)
            if (ier.ne.0) return
            nrect = nrect + 1
            if (idir.ne.0) nrect = nrect + 1
         enddo
      enddo

      return
      end

C
C
C
      subroutine drq_stell_skel(nuv,norder,npatches,
     1     triaskel,ier)
c
c  The parameter triangles of the stellarator mesh (see
c  drq_stellarator), two for each rectangle.
c
c  Input arguments:
c    - nuv: integer *8 (2)
c        numbers of intervals in phi and theta
c    - norder: integer *8
c        order of the patches
c    - npatches: integer *8
c        number of triangles (drq_stellarator_mem)
c
c  Output arguments:
c    - triaskel: real *8 (3,3,npatches)
c        triaskel(1:3,j,i) = (theta,phi,0) at vertex j of triangle i
c    - ier: integer *8
c        error code: 0 on success, 8 if there are fewer than npatches
c        triangles, 12 if there are more; other values are passed on
c        from drq_stell_split
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nuv(2),norder,npatches,ier
      real *8 triaskel(3,3,npatches)

      ier = 0
      pi = 4.0d0*datan(1.0d0)
      ipatch = 0
      do ip = 1,nuv(1)
         p0 = dble(2*ip-1)*pi/dble(nuv(1))
         p1 = dble(2*ip+1)*pi/dble(nuv(1))
         do it = 1,nuv(2)
            t0 = dble(2*it-1)*pi/dble(nuv(2))
            t1 = dble(2*it+1)*pi/dble(nuv(2))
            call drq_stell_split(nuv,norder,ip,it,
     1         idir,ier)
            if (ier.ne.0) return
            if (idir.eq.1) then
               tm = 0.5d0*(t0+t1)
               call drq_stell_add_rect(t0,tm,p0,p1,
     1            npatches,ipatch,triaskel,ier)
               if (ier.ne.0) return
               call drq_stell_add_rect(tm,t1,p0,p1,
     1            npatches,ipatch,triaskel,ier)
               if (ier.ne.0) return
            else if (idir.eq.2) then
               pm = 0.5d0*(p0+p1)
               call drq_stell_add_rect(t0,t1,p0,pm,
     1            npatches,ipatch,triaskel,ier)
               if (ier.ne.0) return
               call drq_stell_add_rect(t0,t1,pm,p1,
     1            npatches,ipatch,triaskel,ier)
               if (ier.ne.0) return
            else
               call drq_stell_add_rect(t0,t1,p0,p1,
     1            npatches,ipatch,triaskel,ier)
               if (ier.ne.0) return
            endif
         enddo
      enddo
      if (ipatch.ne.npatches) ier = 8

      return
      end

C
C
C
      subroutine drq_stell_add_rect(t0,t1,p0,p1,
     1   npatches,ipatch,triaskel,ier)
c
c  Append the parameter rectangle [t0,t1] x [p0,p1] (theta x phi) as
c  the triangles with the vertices (t0,p0), (t1,p0), (t0,p1) and
c  (t1,p1), (t0,p1), (t1,p0).
c
c  Input arguments:
c    - t0: real *8
c        lower end of the theta interval
c    - t1: real *8
c        upper end of the theta interval
c    - p0: real *8
c        lower end of the phi interval
c    - p1: real *8
c        upper end of the phi interval
c    - npatches: integer *8
c        number of triangles that triaskel holds
c
c  Input/output arguments:
c    - ipatch: integer *8
c        number of triangles stored, incremented by 2
c    - triaskel: real *8 (3,3,npatches)
c        triangles ipatch+1 and ipatch+2 are set
c
c  Output arguments:
c    - ier: integer *8
c        error code: 12 if triaskel has no room for two more
c        triangles; not set otherwise
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 npatches,ipatch,ier
      real *8 t0,t1,p0,p1,triaskel(3,3,npatches)

      if (ipatch+2.gt.npatches) then
         ier = 12
         return
      endif
      ipatch = ipatch + 1
      triaskel(1,1,ipatch) = t0
      triaskel(2,1,ipatch) = p0
      triaskel(3,1,ipatch) = 0.0d0
      triaskel(1,2,ipatch) = t1
      triaskel(2,2,ipatch) = p0
      triaskel(3,2,ipatch) = 0.0d0
      triaskel(1,3,ipatch) = t0
      triaskel(2,3,ipatch) = p1
      triaskel(3,3,ipatch) = 0.0d0
      ipatch = ipatch + 1
      triaskel(1,1,ipatch) = t1
      triaskel(2,1,ipatch) = p1
      triaskel(3,1,ipatch) = 0.0d0
      triaskel(1,2,ipatch) = t0
      triaskel(2,2,ipatch) = p1
      triaskel(3,2,ipatch) = 0.0d0
      triaskel(1,3,ipatch) = t1
      triaskel(2,3,ipatch) = p0
      triaskel(3,3,ipatch) = 0.0d0

      return
      end

C
C
C
      subroutine drq_stell_split(nuv,norder,ip,it,
     1   idir,ier)
c
c  The direction in which the parameter rectangle with the indices
c  ip (phi) and it (theta) of the stellarator mesh is bisected:
c  idir = 1 (theta) if its image is more than 1.65 times longer in
c  theta than in phi, idir = 2 (phi) in the opposite case, idir = 0
c  otherwise.  The lengths are the distances between the images of the
c  outermost zeros of the Legendre polynomial of degree norder+1.
c
c  Input arguments:
c    - nuv: integer *8 (2)
c        numbers of intervals in phi and theta
c    - norder: integer *8
c        order of the patches
c    - ip: integer *8
c        index of the phi interval
c    - it: integer *8
c        index of the theta interval
c
c  Output arguments:
c    - idir: integer *8
c        0 no bisection, 1 bisection in theta, 2 bisection in phi
c    - ier: integer *8
c        error code: 0 on success, 4 if norder < 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nuv(2),norder,ip,it,idir,ier
      real *8 x0,x1,pt0(3),pt1(3),pt2(3),dummy(3,2)

      ier = 0
      idir = 0
      call drq_lege_outer(norder+1,x0,x1,ier)
      if (ier.ne.0) return
      pi = 4.0d0*datan(1.0d0)
      theta0 = (x0 + dble(2*it))*pi/dble(nuv(2))
      theta1 = (x1 + dble(2*it))*pi/dble(nuv(2))
      phi0 = (x0 + dble(2*ip))*pi/dble(nuv(1))
      phi1 = (x1 + dble(2*ip))*pi/dble(nuv(1))
      call drq_stell_chart(theta0,phi0,pt0,dummy)
      call drq_stell_chart(theta1,phi0,pt1,dummy)
      call drq_stell_chart(theta0,phi1,pt2,dummy)
      dt = dsqrt((pt1(1)-pt0(1))**2 + (pt1(2)-pt0(2))**2
     1   + (pt1(3)-pt0(3))**2)
      dp = dsqrt((pt2(1)-pt0(1))**2 + (pt2(2)-pt0(2))**2
     1   + (pt2(3)-pt0(3))**2)
      if (dt.gt.1.65d0*dp) idir = 1
      if (dp.gt.1.65d0*dt) idir = 2

      return
      end

C
C
C
      subroutine drq_lege_outer(n,x0,x1,ier)
c
c  The outermost zeros x0 = -x1 and x1 of the Legendre polynomial of
c  degree n, by Newton's method from cos(3*pi/(4*n+2)); x0 = x1 = 0
c  for n = 1.
c
c  Input arguments:
c    - n: integer *8
c        degree, n >= 1
c
c  Output arguments:
c    - x0: real *8
c        smallest zero
c    - x1: real *8
c        largest zero
c    - ier: integer *8
c        error code: 0 on success, 4 if n <= 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n,ier
      real *8 x0,x1,p,dp,dx

      ier = 0
      if (n.le.0) then
         ier = 4
         return
      endif
      if (n.eq.1) then
         x0 = 0.0d0
         x1 = 0.0d0
         return
      endif
      pi = 4.0d0*datan(1.0d0)
      x = dcos(pi*3.0d0/dble(4*n+2))
      do iter = 1,20
         call drq_lege_pder(n,x,p,dp)
         dx = -p/dp
         x = x + dx
         if (dabs(dx).lt.1.0d-15) goto 1000
      enddo
 1000 continue
      x1 = x
      x0 = -x

      return
      end

C
C
C
      subroutine drq_lege_pder(n,x,p,dp)
c
c  The Legendre polynomial p = P_n(x) and its derivative dp = P_n'(x),
c  by the three-term recurrence; x must not be 1 or -1 for n >= 2.
c
c  Input arguments:
c    - n: integer *8
c        degree, n >= 0
c    - x: real *8
c        the point
c
c  Output arguments:
c    - p: real *8
c        P_n(x)
c    - dp: real *8
c        P_n'(x)
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 n
      real *8 x,p,dp,p0,p1,p2

      if (n.eq.0) then
         p = 1.0d0
         dp = 0.0d0
         return
      endif
      p0 = 1.0d0
      p1 = x
      if (n.eq.1) then
         p = p1
         dp = 1.0d0
         return
      endif
      do k = 2,n
         p2 = (dble(2*k-1)*x*p1 - dble(k-1)*p0)/dble(k)
         p0 = p1
         p1 = p2
      enddo
      p = p1
      dp = dble(n)*(x*p1-p0)/(x*x-1.0d0)

      return
      end

C
C
C
      subroutine drq_stell_eval(itri,u,v,xyz,dxyzduv,
     1     triaskel)
c
c  The point xyz of the stellarator at the local coordinates (u,v) of
c  parameter triangle itri, and its derivatives dxyzduv(:,1) = dx/du
c  and dxyzduv(:,2) = dx/dv.
c
c  Input arguments:
c    - itri: integer *8
c        parameter triangle
c    - u: real *8
c        first local coordinate
c    - v: real *8
c        second local coordinate
c    - triaskel: real *8 (3,3,*)
c        parameter triangles (drq_stell_skel)
c
c  Output arguments:
c    - xyz: real *8 (3)
c        point of the stellarator
c    - dxyzduv: real *8 (3,2)
c        dx/du and dx/dv
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 itri
      real *8 u,v,xyz(3),dxyzduv(3,2),triaskel(3,3,*)
      real *8 dxyzdst(3,2)

      s0 = triaskel(1,1,itri)
      t0 = triaskel(2,1,itri)
      s1 = triaskel(1,2,itri)
      t1 = triaskel(2,2,itri)
      s2 = triaskel(1,3,itri)
      t2 = triaskel(2,3,itri)

      s = s0 + u*(s1-s0) + v*(s2-s0)
      t = t0 + u*(t1-t0) + v*(t2-t0)
      call drq_stell_chart(s,t,xyz,dxyzdst)

      dsdu = s1 - s0
      dsdv = s2 - s0
      dtdu = t1 - t0
      dtdv = t2 - t0

      do i = 1,3
         dxyzduv(i,1) = dxyzdst(i,1)*dsdu + dxyzdst(i,2)*dtdu
         dxyzduv(i,2) = dxyzdst(i,1)*dsdv + dxyzdst(i,2)*dtdv
      enddo

      return
      end

C
C
C
      subroutine drq_stell_chart(theta,phi,xyz,dxyzdst)
c
c  The stellarator chart xyz(theta,phi) (see drq_stellarator) and its
c  derivatives dxyzdst(:,1) = dx/dtheta and dxyzdst(:,2) = dx/dphi.
c
c  Input arguments:
c    - theta: real *8
c        toroidal angle
c    - phi: real *8
c        poloidal angle
c
c  Output arguments:
c    - xyz: real *8 (3)
c        point of the stellarator
c    - dxyzdst: real *8 (3,2)
c        dx/dtheta and dx/dphi
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      real *8 theta,phi,xyz(3),dxyzdst(3,2)
      real *8 r,z,rt,rp,zt,zp,ct,st

      ct = dcos(theta)
      st = dsin(theta)
      r = 4.5d0
     1   + 0.17d0*dcos(2.0d0*phi-theta)
     2   + 0.11d0*dcos(2.0d0*phi)
     3   + 0.75d0*dcos(phi)
     4   + 0.07d0*dcos(phi+theta)
     5   - 0.45d0*dcos(theta-phi)
      z = 0.17d0*dsin(2.0d0*phi-theta)
     1   + 0.11d0*dsin(2.0d0*phi)
     2   + 1.25d0*dsin(phi)
     3   + 0.07d0*dsin(phi+theta)
     4   - 0.45d0*dsin(theta-phi)

      rt = 0.17d0*dsin(2.0d0*phi-theta)
     1   - 0.07d0*dsin(phi+theta)
     2   + 0.45d0*dsin(theta-phi)
      zt = -0.17d0*dcos(2.0d0*phi-theta)
     1   + 0.07d0*dcos(phi+theta)
     2   - 0.45d0*dcos(theta-phi)
      rp = -0.34d0*dsin(2.0d0*phi-theta)
     1   - 0.22d0*dsin(2.0d0*phi)
     2   - 0.75d0*dsin(phi)
     3   - 0.07d0*dsin(phi+theta)
     4   - 0.45d0*dsin(theta-phi)
      zp = 0.34d0*dcos(2.0d0*phi-theta)
     1   + 0.22d0*dcos(2.0d0*phi)
     2   + 1.25d0*dcos(phi)
     3   + 0.07d0*dcos(phi+theta)
     4   + 0.45d0*dcos(theta-phi)

      xyz(1) = r*ct
      xyz(2) = r*st
      xyz(3) = z

      dxyzdst(1,1) = rt*ct - r*st
      dxyzdst(2,1) = rt*st + r*ct
      dxyzdst(3,1) = zt
      dxyzdst(1,2) = rp*ct
      dxyzdst(2,2) = rp*st
      dxyzdst(3,2) = zp

      return
      end

C
C
C
      subroutine drq_startorus_skel(nuv,npatches,triaskel)
c
c  The parameter triangles of the star-shaped torus: [0,2*pi]**2 is
c  divided into nuv(1) intervals in s, taken from s = 2*pi downward so
c  that the normals point outward, and nuv(2) intervals in t; each
c  rectangle gives two triangles.
c
c  Input arguments:
c    - nuv: integer *8 (2)
c        numbers of intervals in s and t
c    - npatches: integer *8
c        number of triangles, 2*nuv(1)*nuv(2)
c
c  Output arguments:
c    - triaskel: real *8 (3,3,npatches)
c        triaskel(1:3,j,i) = (s,t,0) at vertex j of triangle i
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nuv(2),npatches
      real *8 triaskel(3,3,npatches)

      pi = 4.0d0*datan(1.0d0)
      du = 2.0d0*pi/dble(nuv(1))
      dv = 2.0d0*pi/dble(nuv(2))
      ip = 0
      do iu = 1,nuv(1)
         s0 = 2.0d0*pi - dble(iu-1)*du
         s1 = 2.0d0*pi - dble(iu)*du
         do iv = 1,nuv(2)
            t0 = dble(iv-1)*dv
            t1 = dble(iv)*dv
            ip = ip + 1
            triaskel(1,1,ip) = s0
            triaskel(2,1,ip) = t0
            triaskel(3,1,ip) = 0.0d0
            triaskel(1,2,ip) = s1
            triaskel(2,2,ip) = t0
            triaskel(3,2,ip) = 0.0d0
            triaskel(1,3,ip) = s0
            triaskel(2,3,ip) = t1
            triaskel(3,3,ip) = 0.0d0
            ip = ip + 1
            triaskel(1,1,ip) = s1
            triaskel(2,1,ip) = t1
            triaskel(3,1,ip) = 0.0d0
            triaskel(1,2,ip) = s0
            triaskel(2,2,ip) = t1
            triaskel(3,2,ip) = 0.0d0
            triaskel(1,3,ip) = s1
            triaskel(2,3,ip) = t0
            triaskel(3,3,ip) = 0.0d0
         enddo
      enddo

      return
      end

C
C
C
      subroutine drq_startorus_eval(itri,u,v,xyz,dxyzduv,
     1     triaskel,radii,scales,nosc)
c
c  The point xyz of the star-shaped torus at the local coordinates
c  (u,v) of parameter triangle itri, and its derivatives
c  dxyzduv(:,1) = dx/du and dxyzduv(:,2) = dx/dv.
c
c  Input arguments:
c    - itri: integer *8
c        parameter triangle
c    - u: real *8
c        first local coordinate
c    - v: real *8
c        second local coordinate
c    - triaskel: real *8 (3,3,*)
c        parameter triangles (drq_startorus_skel)
c    - radii: real *8 (3)
c        radii of the torus (drq_startorus)
c    - scales: real *8 (3)
c        scale factors of x, y and z
c    - nosc: integer *8
c        number of oscillations of the minor radius
c
c  Output arguments:
c    - xyz: real *8 (3)
c        point of the torus
c    - dxyzduv: real *8 (3,2)
c        dx/du and dx/dv
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 itri,nosc
      real *8 u,v,xyz(3),dxyzduv(3,2),triaskel(3,3,*)
      real *8 radii(3),scales(3),dxyzdst(3,2)

      s0 = triaskel(1,1,itri)
      t0 = triaskel(2,1,itri)
      s1 = triaskel(1,2,itri)
      t1 = triaskel(2,2,itri)
      s2 = triaskel(1,3,itri)
      t2 = triaskel(2,3,itri)

      s = s0 + u*(s1-s0) + v*(s2-s0)
      t = t0 + u*(t1-t0) + v*(t2-t0)
      call drq_startorus_chart(s,t,radii,scales,nosc,xyz,dxyzdst)

      dsdu = s1 - s0
      dsdv = s2 - s0
      dtdu = t1 - t0
      dtdv = t2 - t0

      do i = 1,3
         dxyzduv(i,1) = dxyzdst(i,1)*dsdu + dxyzdst(i,2)*dtdu
         dxyzduv(i,2) = dxyzdst(i,1)*dsdv + dxyzdst(i,2)*dtdv
      enddo

      return
      end

C
C
C
      subroutine drq_startorus_chart(s,t,radii,scales,nosc,xyz,
     1     dxyzdst)
c
c  The chart xyz(s,t) of the star-shaped torus of fmm3dbie's
c  get_startorus_npat (see drq_startorus) and its derivatives
c  dxyzdst(:,1) = dx/ds and dxyzdst(:,2) = dx/dt, for the radii,
c  scales and nosc of drq_startorus.  This is not the chart of
c  fmm3dbie's wtorus_eval, whose major radius (the center of the tube)
c  oscillates with the toroidal angle.
c
c  Input arguments:
c    - s: real *8
c        poloidal angle
c    - t: real *8
c        toroidal angle
c    - radii: real *8 (3)
c        major radius, minor radius, and amplitude of the oscillation
c        of the minor radius
c    - scales: real *8 (3)
c        scale factors of x, y and z
c    - nosc: integer *8
c        number of oscillations of the minor radius
c
c  Output arguments:
c    - xyz: real *8 (3)
c        point of the torus
c    - dxyzdst: real *8 (3,2)
c        dx/ds and dx/dt
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 nosc
      real *8 s,t,radii(3),scales(3),xyz(3),dxyzdst(3,2)

      rr = radii(2) + radii(3)*dcos(dble(nosc)*s)
      rp = -radii(3)*dble(nosc)*dsin(dble(nosc)*s)
      rho = radii(1) + rr*dcos(s)
      zval = rr*dsin(s)
      rhos = rp*dcos(s) - rr*dsin(s)
      zs = rp*dsin(s) + rr*dcos(s)

      xyz(1) = scales(1)*rho*dcos(t)
      xyz(2) = scales(2)*rho*dsin(t)
      xyz(3) = scales(3)*zval

      dxyzdst(1,1) = scales(1)*rhos*dcos(t)
      dxyzdst(2,1) = scales(2)*rhos*dsin(t)
      dxyzdst(3,1) = scales(3)*zs
      dxyzdst(1,2) = -scales(1)*rho*dsin(t)
      dxyzdst(2,2) =  scales(2)*rho*dcos(t)
      dxyzdst(3,2) = 0.0d0

      return
      end
