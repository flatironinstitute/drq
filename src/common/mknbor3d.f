c
c  This file contains the neighbors of a box of the uniform grid of
c  nside**3 boxes of binsort3d.f.
c
c  Routines in this file:
c    - mknbor3d: a box and the boxes that touch it
c
      subroutine mknbor3d(ibox,nside,nbors,nnbors)
c
c  The boxes of the grid of nside**3 boxes (numbered with x fastest,
c  then y, then z) that share a face, an edge or a vertex with box
c  ibox, and ibox itself, in increasing order.
c
c  Input arguments:
c    - ibox: integer *8
c        box
c    - nside: integer *8
c        number of boxes along each edge of the grid
c
c  Output arguments:
c    - nbors: integer *8 (27)
c        the boxes, in nbors(1:nnbors)
c    - nnbors: integer *8
c        number of boxes, at most 27; 0 if nside <= 0
c
      implicit real *8 (a-h,o-z)
      implicit integer *8 (i-n)
      integer *8 ibox,nside,nbors(27),nnbors
      integer *8 ix,iy,iz,jx,jy,jz,kx,ky,kz,irem
      integer *8 nxy,jbox

      nnbors = 0
      if (nside.le.0) return

      nxy = nside*nside
      iz = (ibox-1)/nxy + 1
      irem = ibox - (iz-1)*nxy
      iy = (irem-1)/nside + 1
      ix = irem - (iy-1)*nside

      do kz = -1,1
         jz = iz + kz
         if (jz.ge.1 .and. jz.le.nside) then
            do ky = -1,1
               jy = iy + ky
               if (jy.ge.1 .and. jy.le.nside) then
                  do kx = -1,1
                     jx = ix + kx
                     if (jx.ge.1 .and. jx.le.nside) then
                        jbox = jx + (jy-1)*nside
     1                       + (jz-1)*nxy
                        nnbors = nnbors + 1
                        nbors(nnbors) = jbox
                     endif
                  enddo
               endif
            enddo
         endif
      enddo

      return
      end
