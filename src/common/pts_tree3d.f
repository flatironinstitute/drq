c
c  This file contains routines of FMM3D's adaptive point tree
c  (src/Common/pts_tree3d.f) used to build the tree of DMK: the
c  sorting of the points of a box into its children, the conversion to
c  a level-restricted tree, the reorganization of the tree arrays, and
c  the sorting of points into the boxes.  The routines are renamed with
c  the prefix drq_, since their names clash with FMM3D and DMK, and
c  tree_refine_boxes_flag is called as drq_tree_refine_flag; the tree
c  builders (pts_tree_mem, pts_tree_build, ...) are omitted, and the
c  code is otherwise unchanged.
c
c  Routines in this file:
c    - drq_sort_pts_to_children: sort the points of a box into its
c        eight children
c    - drq_pts_tree_fix_lr: make an adaptive tree level restricted
c    - drq_pts_tree_reorg: reorganize the tree arrays after the
c        refinement
c    - drq_pts_tree_sort: sort points into the boxes of a tree
c
c  As in FMM3D, the tree array itree(ltree) holds laddr, ilevel,
c  iparent, nchild, ichild, ncoll and coll, starting at
c  iptr(1),...,iptr(7), and iptr(8) = ltree+1.
c
      subroutine drq_sort_pts_to_children(ibox, nboxes, centers,
     1   ichild, src, ns, isrc, isrcse)
      implicit double precision (a-h,o-z)
      integer *8 nboxes,ibox, ns
      double precision centers(3,nboxes),src(3,ns)
      integer *8 isrc(ns),isrcse(2,nboxes)
      integer *8 ichild(8,nboxes)
      integer *8 iss, nsc(8)
      integer *8, allocatable :: isrctmp(:)

c           Allocate temporary array to figure out which child you
c           belong to
c           which child?  1,2,3,4,5,6,7,8? counter ns1,ns2,ns3,ns4,
c           ns5,ns6,ns7,ns8
c           The box nomenclature is as follows
c           3   4       7  8       <--- Looking down in z direction
c           1   2       5  6
c
c           If the parent box center is at the origin then the centers
c           of box i have co-ordinates
c           1     x<0,y<0,z<0
c           2     x>0,y<0,z<0
c           3     x<0,y>0,z<0
c           4     x>0,y>0,z<0
c           5     x<0,y<0,z>0
c           6     x>0,y<0,z>0
c           7     x<0,y>0,z>0
c           8     x>0,y>0,z>0
c

      i1234 = isrcse(1,ibox)-1
      i5678 = 0
      npts = isrcse(2,ibox)-isrcse(1,ibox)+1
      allocate(isrctmp(npts))

      do iss=isrcse(1,ibox),isrcse(2,ibox)
        if(src(3,isrc(iss))-centers(3,ibox).lt.0) then
          i1234 = i1234+1
          isrc(i1234) = isrc(iss)
        else
          i5678 = i5678 + 1
          isrctmp(i5678) = isrc(iss)
        endif
      enddo

c
c           reorder sources
c
      do i=1,i5678
        isrc(i1234+i) = isrctmp(i)
      enddo


c
c     sort i1234 to i12 and i34
c
      i12 = isrcse(1,ibox)-1
      i34 = 0
      do iss=isrcse(1,ibox),i1234
        if(src(2,isrc(iss))-centers(2,ibox).lt.0) then
          i12 = i12+1
          isrc(i12) = isrc(iss)
        else
          i34 = i34 + 1
          isrctmp(i34) = isrc(iss)
        endif
      enddo
c
c  reorder sources to include 34 in the array
c
      do i=1,i34
        isrc(i12+i) = isrctmp(i)
      enddo

c
c    sort i5678 into i56 and i78
c
      i56 = i1234
      i78 = 0
      do iss=i1234+1,isrcse(2,ibox)
        if(src(2,isrc(iss))-centers(2,ibox).lt.0) then
          i56 = i56+1
          isrc(i56) = isrc(iss)
        else
          i78 = i78 + 1
          isrctmp(i78) = isrc(iss)
        endif
      enddo

c     reorder sources to include 78 in the array      
      do i=1,i78
        isrc(i56+i) = isrctmp(i)
      enddo

      nsc(1) = 0
      nsc(2) = 0
      nsc(3) = 0
      nsc(4) = 0
      nsc(5) = 0
      nsc(6) = 0
      nsc(7) = 0
      nsc(8) = 0
c
c       sort into boxes 1,2
c
      do iss = isrcse(1,ibox),i12
        if(src(1,isrc(iss))-centers(1,ibox).lt.0) then
          isrc(isrcse(1,ibox)+nsc(1)) = isrc(iss)
          nsc(1) = nsc(1)+1
        else
          nsc(2) = nsc(2) + 1
          isrctmp(nsc(2)) = isrc(iss)
        endif
      enddo
c
c      reorder sources so that sources in 2 are at end of array
c
      do i=1,nsc(2)
        isrc(isrcse(1,ibox)+nsc(1)+i-1) = isrctmp(i)
      enddo
c
c    sort intow boxes 3,4 
c 
      do iss=i12+1,i1234
        if(src(1,isrc(iss))-centers(1,ibox).lt.0) then
          isrc(i12+1+nsc(3)) = isrc(iss)
          nsc(3) = nsc(3) + 1
        else
          nsc(4) = nsc(4) + 1
          isrctmp(nsc(4)) = isrc(iss)
        endif
      enddo

      do i=1,nsc(4)
        isrc(i12+nsc(3)+i) = isrctmp(i)
      enddo

c
c   sort into boxes 5,6
c
      do iss=i1234+1,i56
        if(src(1,isrc(iss))-centers(1,ibox).lt.0) then
          isrc(i1234+1+nsc(5)) = isrc(iss)
          nsc(5) = nsc(5) + 1
        else
          nsc(6) = nsc(6) + 1
          isrctmp(nsc(6)) = isrc(iss)
        endif
      enddo

      do i=1,nsc(6)
        isrc(i1234+nsc(5)+i) = isrctmp(i)
      enddo
c
c   End of sorting sources into boxes 5 and 6
c

c
c    sort into boxes 7 and 8
c
      do iss=i56+1,isrcse(2,ibox)
        if(src(1,isrc(iss))-centers(1,ibox).lt.0) then
          isrc(i56+1+nsc(7)) = isrc(iss)
          nsc(7) = nsc(7) + 1
        else
          nsc(8) = nsc(8) + 1
          isrctmp(nsc(8)) = isrc(iss)
        endif
      enddo

      do i=1,nsc(8)
        isrc(i56+nsc(7)+i) = isrctmp(i)
      enddo
c
c   End of sorting sources into boxes 5 and 6


      istart = isrcse(1,ibox)
      do i=1,8
        jbox = ichild(i,ibox)
        isrcse(1,jbox) = istart
        isrcse(2,jbox) = istart + nsc(i)-1
        istart = istart + nsc(i)
      enddo

c
c

      return
      end
c       
c
c-------------------------------------------------------------      
      subroutine drq_pts_tree_fix_lr(centers,nlevels,nboxes,
     1       boxsize,nbmax,nlmax,iper,laddr,ilevel,iparent,nchild,
     2       ichild,nnbors,nbors)
c
c
c       convert an adaptive tree into a level restricted tree
c
      implicit none
      integer *8 nlevels,nboxes,nlmax
      integer *8 nbmax,iper
      double precision centers(3,nbmax),boxsize(0:nlmax)
      integer *8 laddr(2,0:nlmax),ilevel(nbmax),iparent(nbmax)
      integer *8 nchild(nbmax),ichild(8,nbmax),nnbors(nbmax)
      integer *8 nbors(27,nbmax)
      integer *8 laddrtail(2,0:nlmax),isum
      integer *8, allocatable :: iflag(:)

      integer *8 i,j,k,l,ibox,jbox,kbox,ilev,idad,igranddad
      integer *8 nbloc,ict
      double precision xdis,ydis,zdis,distest

      allocate(iflag(nbmax))

c     Initialize flag array
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i)
      do i=1,nboxes
         iflag(i) = 0
      enddo
C$OMP END PARALLEL DO     



c     Flag boxes that violate level restriction by "1"
c     Violatioin refers to any box that is directly touching
c     a box that is more than one level finer
c
c     Method:
c     1) Carry out upward pass. For each box B, look at
c     the colleagues of B's grandparent
c     2) See if any of those colleagues are childless and in
c     contact with B.
c
c     Note that we only need to get up to level two, as
c     we will not find a violation at level 0 and level 1
c
c     For such boxes, we set iflag(i) = 1
c
      do ilev=nlevels,2,-1
c        This is the distance to test if two boxes separated
c        by two levels are touching
         distest = 1.05d0*(boxsize(ilev-1) + boxsize(ilev-2))/2.0d0
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ibox,idad,igranddad,i,jbox)         
C$OMP$ PRIVATE(ict,xdis,ydis,zdis)
         do ibox = laddr(1,ilev),laddr(2,ilev) 
            idad = iparent(ibox)
            igranddad = iparent(idad)
            
c           Loop over colleagues of granddad            
            do i=1,nnbors(igranddad)
               jbox = nbors(i,igranddad)
c              Check if the colleague of grandad
c              is a leaf node. This automatically
c              eliminates the granddad
               if(nchild(jbox).eq.0.and.iflag(jbox).eq.0) then
                   xdis = centers(1,jbox) - centers(1,idad)
                   ydis = centers(2,jbox) - centers(2,idad)
                   zdis = centers(3,jbox) - centers(3,idad)
                   ict = 0
                   if(abs(xdis).le.distest) ict = ict + 1
                   if(abs(ydis).le.distest) ict = ict + 1
                   if(abs(zdis).le.distest) ict = ict + 1
                   if(ict.eq.3) then
                      iflag(jbox) = 1
                   endif
               endif
c              End of checking criteria for the colleague of
c              granddad
            enddo
c           End of looping over colleagues of
c           granddad
         enddo
c        End of looping over boxes at ilev         
C$OMP END PARALLEL DO
      enddo
c     End of looping over levels and flagging boxes


c     Find all boxes that need to be given a flag+
c     A flag+ box will be denoted by setting iflag(box) = 2
c     This refers to any box that is not already flagged and
c     is bigger than and is contacting a flagged box
c     or another box that has already been given a flag +.
c     It is found by performing an upward pass and looking
c     at the flagged box's parents colleagues and a flag+
c     box's parents colleagues and seeing if they are
c     childless and present the case where a bigger box 
c     is contacting a flagged or flag+ box.

      do ilev = nlevels,1,-1
c        This is the distance to test if two boxes separated
c        by one level are touching
         distest = 1.05d0*(boxsize(ilev) + boxsize(ilev-1))/2.0d0
C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ibox,idad,i,jbox,xdis,ydis)
C$OMP$PRIVATE(zdis,ict)
         do ibox = laddr(1,ilev),laddr(2,ilev)
            if(iflag(ibox).eq.1.or.iflag(ibox).eq.2) then
               idad = iparent(ibox)
c              Loop over dad's colleagues               
               do i=1,nnbors(idad)
                  jbox = nbors(i,idad)
c                 Check if the colleague of dad
c                 is a leaf node. This automatically
c                 eliminates the dad
                  if(nchild(jbox).eq.0.and.iflag(jbox).eq.0) then
                     xdis = centers(1,jbox) - centers(1,ibox)
                     ydis = centers(2,jbox) - centers(2,ibox)
                     zdis = centers(3,jbox) - centers(3,ibox)
                     ict = 0
                     if(abs(xdis).le.distest) ict = ict + 1
                     if(abs(ydis).le.distest) ict = ict + 1
                     if(abs(zdis).le.distest) ict = ict + 1
                     if(ict.eq.3) then
                        iflag(jbox) = 2
                     endif
                  endif
c                 End of checking criteria for the colleague of
c                dad
               enddo
c              End of looping over dad's colleagues               
            endif
c           End of checking if current box is relevant for
c           flagging flag+ boxes
         enddo
c        End of looping over boxes at ilev        
C$OMP END PARALLEL DO 
      enddo
c     End of looping over levels

c     Subdivide all flag and flag+ boxes. Flag all the children
c     of flagged boxes as flag++. Flag++ boxes are denoted
c     by setting iflag(box) = 3. The flag++ boxes need 
c     to be checked later to see which of them need further
c     refinement. While creating new boxes, we will
c     need to update all the tree structures as well.
c     Note that all the flagged boxes live between
c     levels 1 and nlevels - 2. We process the boxes via a
c     downward pass. We first determine the number of boxes
c     that are going to be subdivided at each level and 
c     everything else accordingly
      do ilev = 0,nlevels
         laddrtail(1,ilev) = 0
         laddrtail(2,ilev) = -1
      enddo

 
      do ilev = 1,nlevels-2
c        First subdivide all the flag and flag+
c        boxes with boxno nboxes+1, nboxes+ 2
c        and so on. In the second step, we reorganize
c        all the structures again to bring it back
c        in the standard format

         laddrtail(1,ilev+1) = nboxes+1


         nbloc = laddr(2,ilev)-laddr(1,ilev)+1
         call drq_tree_refine_flag(iflag,nbmax,laddr(1,ilev),
     1    nbloc,centers,boxsize(ilev+1),nboxes,ilev,ilevel,iparent,
     2    nchild,ichild)


         laddrtail(2,ilev+1) = nboxes
      enddo
c     Reorganize the tree to get it back in the standard format

      call drq_pts_tree_reorg(nboxes,centers,nlevels,laddr,
     1          laddrtail,ilevel,iparent,nchild,ichild,
     2          iflag)

c     Compute colleague information again      

C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j)
      do i=1,nboxes
         nnbors(i) = 0
         do j=1,27
            nbors(j,i) = -1
         enddo
      enddo
C$OMP END PARALLEL DO      
      call drq_computecoll(nlevels,nboxes,laddr, boxsize,
     1                   centers,iparent,nchild,
     2                   ichild,iper,nnbors,nbors)

c     Processing of flag and flag+ boxes is done
c     Start processing flag++ boxes. We will use a similar
c     strategy as before. We keep checking the flag++
c     boxes that require subdivision if they still
c     violate the level restriction criterion, create
c     the new boxes, append them to the end of the list to begin
c     with and in the end reorganize the tree structure.
c     We shall accomplish this via a downward pass
c     as new boxes that get added in the downward pass
c     will also be processed simultaneously.
c     We shall additionally also need to keep on updating
c     the colleague information as we proceed in the 
c     downward pass

c     Reset the flags array to remove all the flag and flag+
c     cases. This is to ensure reusability of the subdivide
c     _flag routine to handle the flag++ case

C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ibox)
      do ibox=1,nboxes
         if(iflag(ibox).ne.3) iflag(ibox) = 0
      enddo
C$OMP END PARALLEL DO      
 
      do ilev = 0,nlevels
         laddrtail(1,ilev) = 0
         laddrtail(2,ilev) = -1
      enddo


      do ilev = 2,nlevels-2

c     Step 1: Determine which of the flag++ boxes need
c     further division. In the even a flag++ box needs
c     further subdivision then flag the box with iflag(box) = 1
c     This will again ensure that the subdivide_flag routine
c     will take care of handling the flag++ case
         call drq_updateflags(ilev,nboxes,nlevels,laddr,
     1                    nchild,ichild,nnbors,nbors,centers,
     2                    boxsize,iflag)

         call drq_updateflags(ilev,nboxes,nlevels,laddrtail,
     1                    nchild,ichild,nnbors,nbors,centers,
     2                    boxsize,iflag)
        
c      Step 2: Subdivide all the boxes that need subdivision
c      in the laddr set and the laddrtail set as well
         laddrtail(1,ilev+1) = nboxes + 1

         nbloc = laddr(2,ilev)-laddr(1,ilev)+1
         call drq_tree_refine_flag(iflag,nbmax,laddr(1,ilev),
     1    nbloc,centers,boxsize(ilev+1),nboxes,ilev,ilevel,iparent,
     2    nchild,ichild)

         nbloc = laddrtail(2,ilev)-laddrtail(1,ilev)+1
         call drq_tree_refine_flag(iflag,nbmax,
     1    laddrtail(1,ilev),nbloc,centers,boxsize(ilev+1),
     2    nboxes,ilev,ilevel,iparent,nchild,ichild)

         laddrtail(2,ilev+1) = nboxes         
c      Step 3: Update the colleague information for the newly
c      created boxes

C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ibox,i,idad,jbox,j,kbox)
          do ibox = laddrtail(1,ilev+1),laddrtail(2,ilev+1)
            nnbors(ibox) = 0
c           Find the parent of the current box         
            idad = iparent(ibox)
c           Loop over the neighbors of the parent box
c           to find out colleagues
            do i=1,nnbors(idad)
                jbox = nbors(i,idad)
                do j=1,8
c               ichild(j,jbox) is one of the children of the
c               neighbors of the parent of the current
c               box
                   kbox = ichild(j,jbox)
                   if(kbox.gt.0) then
c               Check if kbox is a nearest neighbor or in list 2
                      if((abs(centers(1,kbox)-centers(1,ibox)).le.
     1                   1.05*boxsize(ilev+1)).and.
     2                   (abs(centers(2,kbox)-centers(2,ibox)).le.
     3                   1.05*boxsize(ilev+1)).and.
     2                   (abs(centers(3,kbox)-centers(3,ibox)).le.
     3                   1.05*boxsize(ilev+1))) then
                     
                         nnbors(ibox) = nnbors(ibox)+1
                         nbors(nnbors(ibox),ibox) = kbox
                      endif
                   endif
                enddo
            enddo
c           End of computing colleagues of box i
         enddo
C$OMP END PARALLEL DO         
      enddo

c     Reorganize tree once again and we are all done      
      call drq_pts_tree_reorg(nboxes,centers,nlevels,laddr,
     1          laddrtail,ilevel,iparent,nchild,ichild,
     2          iflag)

c     Compute colleague information again      

C$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(i,j)
      do i=1,nboxes
         nnbors(i) = 0
         do j=1,27
            nbors(j,i) = -1
         enddo
      enddo
C$OMP END PARALLEL DO    

      call drq_computecoll(nlevels,nboxes,laddr, boxsize,
     1                   centers,iparent,nchild,
     2                   ichild,iper,nnbors,nbors)
      

      return
      end
      

c-------------------------------------------------------------      

      subroutine drq_pts_tree_reorg(nboxes,centers,nlevels,laddr,
     1     laddrtail,ilevel,iparent,nchild,ichild,iflag)

c    This subroutine reorganizes the current data in all the tree
c    arrays to rearrange them in the standard format.
c    The boxes on input are assumed to be arranged in the following
c    format
c    boxes on level i are the boxes from laddr(1,i) to 
c    laddr(2,i) and also from laddrtail(1,i) to laddrtail(2,i)
c
c    At the end of the sorting, the boxes on level i
c    are arranged from laddr(1,i) to laddr(2,i)  
c
c    INPUT/OUTPUT arguments
c    nboxes         in: integer *8
c                   number of boxes
c
c    centers        in/out: double precision(3,nboxes)
c                   x and y coordinates of the center of boxes
c
c    nlevels        in: integer *8
c                   Number of levels in the tree
c
c    laddr          in/out: integer *8(2,0:nlevels)
c                   boxes at level i are numbered between
c                   laddr(1,i) to laddr(2,i)
c
c    laddrtail      in: integer *8(2,0:nlevels)
c                   new boxes to be added to the tree
c                   structure are numbered from
c                   laddrtail(1,i) to laddrtail(2,i)
c
c    ilevel      in/out: integer *8(nboxes)
c                ilevel(i) is the level of box i
c
c    iparent     in/out: integer *8(nboxes)
c                 iparent(i) is the parent of box i
c
c    nchild      in/out: integer *8(nboxes)
c                nchild(i) is the number of children 
c                of box i
c
c    ichild       in/out: integer *8(4,nboxes)
c                 ichild(j,i) is the jth child of box i
c
c    iflag        in/out: integer *8(nboxes)
c                 iflag(i) is a flag for box i required to generate
c                 level restricted tree from adaptive tree

      implicit none
c     Calling sequence variables and temporary variables
      integer *8 nboxes,nlevels
      double precision centers(3,nboxes)
      integer *8 laddr(2,0:nlevels), tladdr(2,0:nlevels)
      integer *8 laddrtail(2,0:nlevels)
      integer *8 ilevel(nboxes)
      integer *8 iparent(nboxes)
      integer *8 nchild(nboxes)
      integer *8 ichild(8,nboxes)
      integer *8 iflag(nboxes)
      
      integer *8, allocatable :: tilevel(:),tiparent(:),tnchild(:)
      integer *8, allocatable :: tichild(:,:),tiflag(:)
      integer *8, allocatable :: iboxtocurbox(:),ilevptr(:),ilevptr2(:)

      double precision, allocatable :: tcenters(:,:)



c     Temporary variables
      integer *8 i,j,k,l
      integer *8 ibox,ilev, curbox,idim,nblev

      allocate(tilevel(nboxes),tiparent(nboxes),tnchild(nboxes))
      allocate(tichild(8,nboxes),tiflag(nboxes),iboxtocurbox(nboxes))
      allocate(tcenters(3,nboxes))

      do ilev = 0,nlevels
         tladdr(1,ilev) = laddr(1,ilev)
         tladdr(2,ilev) = laddr(2,ilev)
      enddo
      call drq_tree_copy(nboxes,centers,ilevel,iparent,nchild,
     1            ichild,tcenters,tilevel,tiparent,
     2            tnchild,tichild)

      do ibox=1,nboxes
         tiflag(ibox) = iflag(ibox)
      enddo
     
c     Rearrange old arrays now

      do ilev = 0,1
         do ibox = laddr(1,ilev),laddr(2,ilev)
           iboxtocurbox(ibox) = ibox
         enddo
      enddo

      allocate(ilevptr(nlevels+1),ilevptr2(nlevels))

      ilevptr(2) = laddr(1,2)

      do ilev=2,nlevels
        nblev = laddr(2,ilev)-laddr(1,ilev)+1
        ilevptr2(ilev) = ilevptr(ilev) + nblev
        nblev = laddrtail(2,ilev)-laddrtail(1,ilev)+1
        ilevptr(ilev+1) = ilevptr2(ilev) + nblev
      enddo

      curbox = laddr(1,2)
      do ilev=2,nlevels
         laddr(1,ilev) = curbox
         do ibox = tladdr(1,ilev),tladdr(2,ilev)
            ilevel(curbox) = tilevel(ibox)
            nchild(curbox) = tnchild(ibox)
            centers(1,curbox) = tcenters(1,ibox)
            centers(2,curbox) = tcenters(2,ibox)
            centers(3,curbox) = tcenters(3,ibox)
            iflag(curbox) = tiflag(ibox)
            iboxtocurbox(ibox) = curbox

            curbox = curbox + 1
         enddo
         do ibox = laddrtail(1,ilev),laddrtail(2,ilev)
            ilevel(curbox) = tilevel(ibox)
            centers(1,curbox) = tcenters(1,ibox)
            centers(2,curbox) = tcenters(2,ibox)
            centers(3,curbox) = tcenters(3,ibox)
            nchild(curbox) = tnchild(ibox)
            iflag(curbox) = tiflag(ibox)
            iboxtocurbox(ibox) = curbox

            curbox = curbox + 1
         enddo
         laddr(2,ilev) = curbox-1
      enddo

c     Handle the parent children part of the tree 
c     using the mapping iboxtocurbox

      do ibox=1,nboxes
         if(tiparent(ibox).eq.-1) iparent(iboxtocurbox(ibox)) = -1
         if(tiparent(ibox).gt.0) 
     1    iparent(iboxtocurbox(ibox)) = iboxtocurbox(tiparent(ibox))
         do i=1,8
            if(tichild(i,ibox).eq.-1) ichild(i,iboxtocurbox(ibox)) = -1
            if(tichild(i,ibox).gt.0) 
     1      ichild(i,iboxtocurbox(ibox)) = iboxtocurbox(tichild(i,ibox))
         enddo
      enddo

      return
      end
c
c
c
c
c
c
      subroutine drq_pts_tree_sort(n,xys,itree,ltree,nboxes,nlevels,
     1   iptr,centers,ixy,ixyse)
      implicit none
      integer *8 iptr(8),ltree,ibox,ilev
      integer *8 i,n,nboxes,nlevels,itree(ltree)
      integer *8 ixy(n),ixyse(2,nboxes)
      double precision xys(3,n),centers(3,nboxes)

      do i=1,n
        ixy(i) = i
      enddo

      ixyse(1,1) = 1
      ixyse(2,1) = n

      do ilev = 0,nlevels-1
        do ibox=itree(2*ilev+1),itree(2*ilev+2)
          if(itree(iptr(4)+ibox-1).gt.0) then
            call drq_sort_pts_to_children(ibox,nboxes,centers,
     1          itree(iptr(5)),xys,n,ixy,ixyse)
          endif
        enddo
      enddo

      return
      end
