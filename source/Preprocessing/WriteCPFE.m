% Read Geof (Zcracks) mesh, convert to abaqus format

% Define tolerance here: number of digits to be round to
global tolerance;
tolerance = 15;

% copyright: Damin Xia

save_flag = false;

%work_dir = '../../crack3/';
%file = 'RVE3.geof';


%**********************************Driver**********************************

%===============================
% File openning and read input
%===============================

% Open the original input file that DOES NOT yet contain periodic boundaries
fid = fopen([work_dir, file]);

[elecon, PeriodicNodes, elset_phase, Nset_lip, slave_elset, master_elset, Front, crack_face_elecon] =...
    ReadInputGeof(fid, save_flag, work_dir);
    


%=====================================
% Identify interface info
%=====================================

[PeriodicNodes, NodeWoutExtra, elecon, ExtraNodes, OpeningSet, IntPair] = ...
                          IdentifyInt(elecon, PeriodicNodes, elset_phase, ...
                          Front, Nset_lip,slave_elset, master_elset, work_dir);


%=====================================
% Identify edge nodes
%=====================================
[CORNERS, leftwithcorner, rightwithcorner, ...
botwithcorner, topwithcorner, backwithcorner, frontwithcorner] = ...
IdentifyEdgeCorner(PeriodicNodes, elecon);


% close files
fclose(fid);

%==========================
% Write Abaqus input file
%==========================
abaqus_flag = 1; % 1 = write; 0 = Not write
pbc_flag = 0; % 1 = apply PBC; 0 = Not apply PBC
if (abaqus_flag == 1) 
    fidCPFE = fopen([work_dir, 'tension_linear.inp'],'w');
    WriteAbaqusInp(fidCPFE, PeriodicNodes, elecon, elset_phase,...
        pbc_flag, IntPair, leftwithcorner, rightwithcorner, ...
        botwithcorner, topwithcorner, backwithcorner, frontwithcorner, ...
        CORNERS, slave_elset, ExtraNodes, crack_face_elecon, ...
        Front, master_elset, work_dir);
end

%*******************************End of Driver******************************





function [elecon, PeriodicNodes, elset_phase, Nset_lip, slave_elset, ...
    master_elset, Front, crack_face_elecon] = ReadInputGeof(inputID, save_flag, work_dir)

    global tolerance
    
    %===============================
    % Read element sets information
    %===============================

    % gmsh only generates elset in total form 

    numelset=0;
    elset_phase={};
    % read element set information and write elecon to file
    eleconFile =  [work_dir, 'elecon.txt'];
    fidw2 = fopen(eleconFile,'w');
    
    % Read each line from the input file until the elecon line is reached
    tline = fgetl(inputID); 
    while strncmp(tline,'**element', 9) == 0
        tline = fgetl(inputID);
    end
    
    tline = fgetl(inputID); 
    tline = fgetl(inputID);
    match = ["c3d4 ", "c3d4r "];
    while strncmp(tline,'***group',8) == 0
        tline = erase(tline, match);
        fprintf(fidw2,'%s \n',tline);
        tline = fgetl(inputID);
    end
    
    count = 0;
    while  ~feof(inputID)
        tline = fgetl(inputID);
        while strncmp(tline,'**elset grain', 13) == 1
            numelset=numelset+1;
            tline = fgetl(inputID);
            elset_temp =[];
            while strncmp(tline,'*',1) == 0
                count = count + 1;
                elecon_temp = str2num(tline);
                elset_temp = [elset_temp, elecon_temp];
                tline = fgetl(inputID);
            end
            elset_phase(numelset)= {elset_temp};
        end     
    end
    elset_phase = elset_phase';    
   
    frewind(inputID);

    % load element connectivity table into array
    load([work_dir, 'elecon.txt'])
    % elecon(:,1) = [1:size(elecon,1)]';
    % writematrix(elecon,'../elecon.txt')

    % Renumber the elements
    eleconstart = elecon(1,1);
    elecon_old = elecon(:, 1);
    elecon_map = [1:size(elecon,1)];
    elecon(:,1) = [1:size(elecon,1)];
    for i=1:numelset
        for j=1:length(elset_phase{i}(:))
            elset_phase{i}(j) = elecon_map(ismember(elecon_old, elset_phase{i}(j)));
        end
    end
    

    %=============================
    % Read nodal information
    %=============================

    % Read each line from the input file until the *Node line is reached
    tline = fgetl(inputID); 
    while strncmp(strtrim(tline),'**node', 6) == 0
        tline = fgetl(inputID);
    end

    % Write the nodes file for each of the nodes in the structure
    nodesfile = [work_dir, 'PeriodicNodes.txt'];
    fidw = fopen(nodesfile,'w');

    % Write to PeriodicNodes.txt file first
    tline = fgetl(inputID);
    tline = fgetl(inputID);
    fprintf(fidw,'%s \n',tline);
    while strncmp(tline,'*',1) == 0
        tline = fgetl(inputID);
        if strncmp(tline,'*',1) == 0
            fprintf(fidw,'%s \n',tline);
        end
    end
    

    % load node information into array
    load([work_dir, 'PeriodicNodes.txt'])
    PeriodicNodes = round(PeriodicNodes,tolerance); % avoid tiny difference
    
    % Read crack front
    tline = fgetl(inputID); 
    while strcmp(strtrim(tline),'**nset FRONT') == 0
        tline = fgetl(inputID);
    end
    tline = fgetl(inputID);
    Front = [];
    while strncmp(tline,'*',1) == 0
        Front = [Front; str2num(tline)'];
        tline = fgetl(inputID);
    end 
    
    % Read each line from the input file until the lip is reached
    tline = fgetl(inputID); 
    while strncmp(strtrim(tline),'**nset lip', 10) == 0
        tline = fgetl(inputID);
    end
    tline = fgetl(inputID);
    Nset_lip = [];
    while strncmp(tline,'*',1) == 0
        Nset_lip = [Nset_lip; str2num(tline)'];
        tline = fgetl(inputID);
    end
    
    % Read each line from the input file until the sides0 is reached
    tline = fgetl(inputID); 
    % master elset
    while strncmp(strtrim(tline),'**elset SIDE0', 13) == 0
        tline = fgetl(inputID);
    end
    tline = fgetl(inputID); 
    master_elset = [];
    while strncmp(tline,'*',1) == 0
        master_elset = [master_elset; str2num(tline)'];
        tline = fgetl(inputID);
    end
    
    %tline = fgetl(inputID); 
    while strncmp(strtrim(tline),'**elset SIDE1', 13) == 0
        tline = fgetl(inputID);
    end
    tline = fgetl(inputID);
    slave_elset = [];
    while strncmp(tline,'*',1) == 0
        slave_elset = [slave_elset; str2num(tline)'];
        tline = fgetl(inputID);
    end
    
    % read crack face
    tline = fgetl(inputID); 
    while strncmp(strtrim(tline),'**faset SIDE0', 14) == 0
        tline = fgetl(inputID);
    end
    tline = fgetl(inputID);
    crack_face_elecon = [];
    while strncmp(tline,'*',1) == 0
        crack_face_elecon = [crack_face_elecon; str2num(tline(3:end))];
        tline = fgetl(inputID);
    end
    
    % read crack face
    % tline = fgetl(inputID); 
    while strncmp(strtrim(tline),'**faset SIDE1', 14) == 0
        tline = fgetl(inputID);
    end
    tline = fgetl(inputID);
    crack_face_elecon_master = [];
    while strncmp(tline,'*',1) == 0
        crack_face_elecon_master = [crack_face_elecon_master; str2num(tline(3:end))];
        tline = fgetl(inputID);
    end
    
   
    % modify slave elset
    for i = 1:size(slave_elset)
        slave_elset(i) = elecon_map(ismember(elecon_old, slave_elset(i)));
    end
    % modify slave elset
    for i = 1:size(master_elset)
        master_elset(i) = elecon_map(ismember(elecon_old, master_elset(i)));
    end
    % switch
    temp = slave_elset;
    slave_elset = master_elset;
    master_elset = temp;
   
    % Renumbering the node if they are not continous
    flag_renum = 0;
    if (PeriodicNodes(end,1) ~= size(PeriodicNodes,1))
        disp('WARNING: Node numbering is NOT continous, renumbering is performed')
        PeriodicNodes_old = PeriodicNodes(:,1);
        map = 1:size(PeriodicNodes,1);
        PeriodicNodes(:,1) = 1:size(PeriodicNodes,1);
        flag_renum = 1;
        % update elecon
        for i=1:size(elecon,1)
            for j=2:size(elecon,2)
                elecon(i,j) = map(ismember(PeriodicNodes_old, elecon(i,j)));
            end
        end
        % update front set
        for i = 1:size(Front)
            Front(i) = map(ismember(PeriodicNodes_old, Front(i)));
        end
        FrontCoord = PeriodicNodes(Front, :);
        % writematrix(FrontCoord, 'Front.txt');
  
       
        % update lip set
        for i = 1:size(Nset_lip)
            Nset_lip(i) = map(ismember(PeriodicNodes_old, Nset_lip(i)));
        end
        % update crack surface
        for i=1:size(crack_face_elecon,1)
            for j=1:size(crack_face_elecon,2)
                crack_face_elecon(i,j) = map(ismember(PeriodicNodes_old, crack_face_elecon(i,j)));
            end
        end
        for i=1:size(crack_face_elecon_master,1)
            for j=1:size(crack_face_elecon_master,2)
                crack_face_elecon_master(i,j) = map(ismember(PeriodicNodes_old, crack_face_elecon_master(i,j)));
            end
        end  
    else
        disp('Node numbering is continous')
        flag_renum = 0;
    end
    
    format1 = '%5d, %12.8f, %12.8f, %12.8f\n';
    if(flag_renum == 1) 
        fprintf(fidw,format1,PeriodicNodes');
    end

    % save variables for debugging
    if (save_flag)
        save elecon.mat
        save PeriodicNodes.mat
        save slave_elset.mat
        save elset_phase.mat
        save Nset_lip.mat
        save Front.mat
    end

end




function [common_faces_slave, common_faces_master] =  ... 
    FindCommonFace(elecon, slave_elset, master_elset, intPair, Front)
% extract slave and master element faces
slave_faces = extractFaces(elecon(slave_elset, 2:end));
master_faces = extractFaces(elecon(master_elset,2:end));
slave_faces_copy = slave_faces;
master_faces_copy = master_faces;

% replace slave nodes with corresponding master nodes
for i = 1:size(intPair, 2)
    slave_faces_copy(slave_faces_copy == intPair(2, i)) = intPair(1, i);
end
slave_faces_copy = sort(slave_faces_copy, 2);
slave_faces_copy(any(ismember(slave_faces_copy, Front), 2), :) = [];

% replace master nodes with corresponding slave nodes
for i = 1:size(intPair, 2)
    master_faces_copy(master_faces_copy == intPair(1, i)) = intPair(2, i);
end
master_faces_copy = sort(master_faces_copy, 2);
master_faces_copy(any(ismember(master_faces_copy, Front), 2), :) = [];

% find common rows in A and B
[~, ia, ib] = intersect(slave_faces_copy, sort(master_faces, 2), 'rows');
% display result
common_faces_master = slave_faces_copy(ia,:);

% find common rows in A and B
[~, ia, ib] = intersect(master_faces_copy, sort(slave_faces, 2), 'rows');
% display result
common_faces_slave = master_faces_copy(ia,:);



% function to extract faces from element connectivity table
function faces = extractFaces(elems)
    faces = [elems(:,[1 2 3]);
             elems(:,[1 2 4]);
             elems(:,[1 3 4]);
             elems(:,[2 3 4])];
end



end






%------------------------------Function 1----------------------------------

function [PeriodicNodes, NodeWoutExtra, elecon_new, ExtraNodes, OpeningSet, IntPair] = IdentifyInt(elecon, ...
          PeriodicNodes, elset_phase, Front, Nset_lip, slave_elset, master_elset, work_dir)
    
    % Openingset
    OpeningSet = setdiff(Nset_lip, Front);

    OpeningSetNodal = PeriodicNodes(OpeningSet, :);
    [B,I] = sortrows(OpeningSetNodal(:,2:end));
    OpeningSet = OpeningSet(I,:);
    IntPair = [OpeningSet(1:2:end)'; OpeningSet(2:2:end)'];
    [~, idx] = sort(IntPair(1,:));
    IntPair = IntPair(:, idx);
    OpeningSet = IntPair(1, :);
                
    % IntNormals = zeros(size(IntPair, 2), 3);
    
    % Create extra interface nodes, appending them to the node table
    ExtraNodes = zeros(length(OpeningSet),4);
    ExtraNodes(:,2:4) = PeriodicNodes(OpeningSet,2:4);
    NodeWoutExtra = size(PeriodicNodes,1) - length(OpeningSet);
    ExtraNodes(:,1) = IntPair(2,:)';

    % Modify elecon
    elecon_new = elecon;
    elecon_interface_slave = elecon(slave_elset,:);
    for i=1:size(elecon_interface_slave,1)
        for j=2:size(elecon_interface_slave,2)
            [flag,location] = ismember(elecon_interface_slave(i,j),IntPair(1,:));
            if(flag==1)
                elecon_new(elecon_interface_slave(i,1),j) = IntPair(2,location);
            end
        end
    end
    
    elecon_interface_master = elecon(master_elset,:);
    for i=1:size(elecon_interface_master,1)
        for j=2:size(elecon_interface_master,2)
            [flag,location] = ismember(elecon_interface_master(i,j),IntPair(2,:));
            if(flag==1)
                elecon_new(elecon_interface_master(i,1),j) = IntPair(1,location);
            end
        end
    end

    % Update elecon.txt
    writematrix(elecon_new,[work_dir, 'elecon.txt'])

end



%--------------------------------Function 6--------------------------------

function [CORNERS, leftwithcorner, rightwithcorner, ...
botwithcorner, topwithcorner, backwithcorner, frontwithcorner] = ...
IdentifyEdgeCorner(PeriodicNodes, elecon)

    %===========================================
    % PBC: Identify the nodes in the pair faces
    %===========================================

    % Proximity to edge to identify face elements
    edgeprox = 1E-6;

    % Proximity to opposite face location to be tied
    prox = 1E-4; 

    % Store node numbering and coordinate seperately 
    Node=PeriodicNodes(:,1); X=PeriodicNodes(:,2);Y=PeriodicNodes(:,3);Z=PeriodicNodes(:,4); 
    loc = [X,Y,Z];

    % Define limits of the model in X,Y,Z
    xmin = min(X);   xmax = max(X);   xdist=xmax-xmin;
    ymin = min(Y);   ymax = max(Y);   ydist=ymax-ymin;
    zmin = min(Z);   zmax = max(Z);   zdist=zmax-zmin;


    % Find the middle node to set to the LockedNode
    xmid = (xmin+xmax)/2;
    zmid = (zmin+zmax)/2;
    ymid = (ymin+ymax)/2;
    Lockednode = knnsearch([X,Y,Z],[xmid,ymid,zmid]);

    % Initialize the count for the number of nodes in each set, these node sets
    % will include corner nodes and will be updated with nodetop ... to
    % exclude corner nodes.
    ntop = 1; nbot = 1; nright = 1; nleft = 1; nfront = 1; nback = 1;
    top = []; bot = []; right = []; left = []; front = []; back = [];

    %initialize coordinates bound of face nodes 
    topbound=[zdist+1, -zdist-1, xdist+1, -xdist-1];% minium z, max z, miniumx, max x
    bottombound=[zdist+1, -zdist-1, xdist+1, -xdist-1];

    rightbound=[ydist+1, -ydist-1, zdist+1, -zdist-1];% minium y, max y, miniumz, max z
    leftbound=[ydist+1, -ydist-1, zdist+1, -zdist-1];

    frontbound=[xdist+1, -xdist-1, ydist+1, -ydist-1];% minium x, max x, minium y, max y
    backbound=[xdist+1, -xdist-1, ydist+1, -ydist-1];

    tic
    % Identify the Nodes in the top,bottom,right,and left of the model
    for i = 1:length(Node)
      % find nodes on Top surface
        if abs(loc(i,2)-ymax) <= edgeprox
            top(ntop) = Node(i);
            ntop = ntop +1;
      % update the min,max z and min, max x coordinates on top surface
            if loc(i,3)<= topbound(1)
                topbound(1)=loc(i,3);
            end
            if loc(i,3)>= topbound(2)
                topbound(2)=loc(i,3);
            end       
            if loc(i,1)<= topbound(3)
                topbound(3)=loc(i,1);
            end

            if loc(i,1)>= topbound(4)
                topbound(4)=loc(i,1);
            end

       % find nodes on Bottom surface
         elseif abs(loc(i,2)-ymin) <= edgeprox
            bot(nbot) = Node(i);
            nbot = nbot +1;
       % update the min and max z and x coordinates on bottom surface
            if loc(i,3)<= bottombound(1)
                bottombound(1)=loc(i,3);
            end
            if loc(i,3)>= bottombound(2)
                bottombound(2)=loc(i,3);
            end       
            if loc(i,1)<= bottombound(3)
                bottombound(3)=loc(i,1);
            end

            if loc(i,1)>= bottombound(4)
                bottombound(4)=loc(i,1);
            end
        end

       % find nodes on Left surface
         if abs(loc(i,1)-xmin) <= edgeprox
            left(nleft) = Node(i);
            nleft = nleft +1;
       % update the min and max y and z coordinates on left surface
            if loc(i,2)<=leftbound(1)
               leftbound(1)= loc(i,2);       
            end

            if loc(i,2)>=leftbound(2)
               leftbound(2)= loc(i,2);       
            end 

            if loc(i,3)<=leftbound(3)
               leftbound(3)= loc(i,3);       
            end

            if loc(i,3)>=leftbound(4)
               leftbound(4)= loc(i,3);       
            end  

       % find nodes on Right surface
         elseif abs(loc(i,1)-xmax) <= edgeprox
            right(nright) = Node(i);
            nright = nright +1;
       % update the min and max y and z coordinates on right surface
            if loc(i,2)<=rightbound(1)
               rightbound(1)= loc(i,2);       
            end

            if loc(i,2)>=rightbound(2)
               rightbound(2)= loc(i,2);       
            end 

            if loc(i,3)<=rightbound(3)
               rightbound(3)= loc(i,3);      
            end

            if loc(i,3)>=rightbound(4)
               rightbound(4)= loc(i,3);       
            end         

         end

       % find nodes on Front surface
         if abs(loc(i,3)-zmax) <= edgeprox
            front(nfront) = Node(i);
            nfront = nfront +1;
       % update min x, maxx, min y, max y on front surface
            if loc(i,1)<=frontbound(1)
                frontbound(1)=loc(i,1);
            end
            if loc(i,1)>=frontbound(2)
                frontbound(2)=loc(i,1);
            end
            if loc(i,2)<=frontbound(3)
                frontbound(3)=loc(i,2);
            end
            if loc(i,2)>=frontbound(4)
                frontbound(4)=loc(i,2);
            end

       % find nodes on back surface
         elseif abs(loc(i,3)-zmin) <= edgeprox
            back(nback) = Node(i);
            nback = nback +1;
        % update min x, maxx, min y, max y on back surface
            if loc(i,1)<=backbound(1)
                backbound(1)=loc(i,1);
            end
            if loc(i,1)>=backbound(2)
                backbound(2)=loc(i,1);
            end
            if loc(i,2)<=backbound(3)
                backbound(3)=loc(i,2);
            end
            if loc(i,2)>=backbound(4)
                backbound(4)=loc(i,2);
            end 
         end
    end
    fprintf('Time to identify facenodes: ');
    toc

    %=======================
    % Find the corner nodes
    %=======================

    tic
    % Identify corner nodes
    CornerCorrd = [xmin,ymin,zmin; xmin,ymin,zmax; xmin,ymax,zmin;...
                   xmin,ymax,zmax; xmax,ymin,zmin; xmax,ymin,zmax;...
                   xmax,ymax,zmin; xmax,ymax,zmax];
    CORNERS = transpose(knnsearch([X,Y,Z],CornerCorrd));

    % Top and topnocorner are used to store the nodes of a face with or without 
    % corner nodes
    topwithcorner=top;
    botwithcorner=bot;
    rightwithcorner=right;
    leftwithcorner=left;
    frontwithcorner=front;
    backwithcorner=back;

    % Exclude the corner nodes from top
    for j=1:size(CORNERS,2)
    % exclude the corner nodes from top    
        flag=double(ismember(top, CORNERS(j)));
        if  (norm(flag, 1))    
            top(ind2sub(size(top,2),find(flag)))=[];
            ntop=ntop-1;
        end

    % exclude the corner nodes from bottom    
        flag=double(ismember(bot, CORNERS(j)));
        if  (norm(flag, 1))    
            bot(ind2sub(size(bot,2),find(flag)))=[];
            nbot=nbot-1;
        end

    % exclude the corner nodes from right    
        flag=double(ismember(right, CORNERS(j)));
        if  (norm(flag, 1))    
            right(ind2sub(size(right,2),find(flag)))=[];
            nright=nright-1;
        end

    % exclude the corner nodes from left    
        flag=double(ismember(left, CORNERS(j)));
        if  (norm(flag, 1))    
            left(ind2sub(size(left,2),find(flag)))=[];
            nleft=nleft-1;
        end

    % exclude the corner nodes from front    
        flag=double(ismember(front, CORNERS(j)));
        if  (norm(flag, 1))    
            front(ind2sub(size(front,2),find(flag)))=[];
            nfront=nfront-1;
        end

    % exclude the corner nodes from back    
        flag=double(ismember(back, CORNERS(j)));
        if  (norm(flag, 1))    
            back(ind2sub(size(back,2),find(flag)))=[];
            nback=nback-1;
        end

    end
    fprintf('Time to identify corner nodes: ');
    toc

    %======================
    % PBC: find edge nodes
    %======================

    % Convention for each edge:
    % (1) two alphebet indicating two axis the edge is perpenticular to;                        
    % (2) lower or upper case indicating has smallest or largerst value along that axis                        
    % (3) two alphebet always follow the x-y-z order                           
    % Example: xzdege indicates its one of the four deges perpenticular to X and Z axis, 
    %          while nodes on this dege has smallest x and z value
    % (4) edge nodes are excluded from corner nodes
    % (5) master edges  are XY, XZ, and YZ. Specific arrays are defined for
    %     master edges to include corner nodes

    tic
    xyedge= find(ismember([X,Y], [xmin,ymin], 'rows'));
    commonconponents=ismember(xyedge, CORNERS);
    xyedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(Z(xyedge));
    xyedge=xyedge(edgenodeorder);
    %
    xYedge= find(ismember([X,Y],[xmin,ymax], 'rows'));
    commonconponents=ismember(xYedge, CORNERS);
    xYedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(Z(xYedge));
    xYedge=xYedge(edgenodeorder);
    %
    Xyedge= find(ismember([X,Y],[xmax,ymin], 'rows'));
    commonconponents=ismember(Xyedge, CORNERS);
    Xyedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(Z(Xyedge));
    Xyedge=Xyedge(edgenodeorder);
    %
    XYedge= find(ismember([X,Y],[xmax,ymax], 'rows'));
    XYedgeWithCorner = XYedge;
    commonconponents=ismember(XYedge, CORNERS);
    XYedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(Z(XYedge));
    XYedge=XYedge(edgenodeorder);
    %
    xzedge= find(ismember([X,Z],[xmin,zmin], 'rows'));
    commonconponents=ismember(xzedge, CORNERS);
    xzedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(Y(xzedge));
    xzedge=xzedge(edgenodeorder);
    %
    xZedge= find(ismember([X,Z],[xmin,zmax], 'rows'));
    commonconponents=ismember(xZedge, CORNERS);
    xZedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(Y(xZedge));
    xZedge=xZedge(edgenodeorder);
    %
    Xzedge= find(ismember([X,Z],[xmax,zmin], 'rows'));
    commonconponents=ismember(Xzedge, CORNERS);
    Xzedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(Y(Xzedge));
    Xzedge=Xzedge(edgenodeorder);
    %
    XZedge= find(ismember([X,Z],[xmax,zmax], 'rows'));
    XZedgeWithCorner = XZedge;
    commonconponents=ismember(XZedge, CORNERS);
    XZedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(Y(XZedge));
    XZedge=XZedge(edgenodeorder);
    %
    yzedge= find(ismember([Y,Z],[ymin,zmin], 'rows'));
    commonconponents=ismember(yzedge, CORNERS);
    yzedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(X(yzedge));
    yzedge=yzedge(edgenodeorder);
    %
    yZedge= find(ismember([Y,Z],[ymin,zmax], 'rows'));
    commonconponents=ismember(yZedge, CORNERS);
    yZedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(X(yZedge));
    yZedge=yZedge(edgenodeorder);
    %
    Yzedge= find(ismember([Y,Z],[ymax,zmin], 'rows'));
    commonconponents=ismember(Yzedge, CORNERS);
    Yzedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(X(Yzedge));
    Yzedge=Yzedge(edgenodeorder);
    %
    YZedge= find(ismember([Y,Z],[ymax,zmax], 'rows'));
    YZedgeWithCorner = YZedge;
    commonconponents=ismember(YZedge, CORNERS);
    YZedge(commonconponents)=[];
    [edgenode, edgenodeorder]=sort(X(YZedge));
    YZedge=YZedge(edgenodeorder);
    %
    fprintf('Time to identify edges: ');
    toc
end



%-------------------------------Function 10--------------------------------

function WriteAbaqusInp(fidCPFE, PeriodicNodes, elecon_new, elset_phase,...
        pbc_flag, IntPair, leftwithcorner, rightwithcorner, ...
        botwithcorner, topwithcorner, backwithcorner, frontwithcorner, ...
        CORNERS, slave_elset, ExtraNodes, crack_face_elecon, ...
        Front, master_elset, work_dir)

[crack_face_elecon_slave, crack_face_elecon_master] =  ... 
    FindCommonFace(elecon_new, slave_elset, master_elset, IntPair, Front); 

writematrix(crack_face_elecon_slave, [work_dir, 'slave_faset.txt']);
writematrix(crack_face_elecon_master, [work_dir, 'master_faset.txt']);
    
    
tic

fprintf("To alter settings in Abaqus input file, modify function WriteAbaqusInp \n")

% write headings
fprintf(fidCPFE,'*Heading\n');
fprintf(fidCPFE,'*Preprint, echo=NO, model=NO, history=NO, contact=NO\n');
fprintf(fidCPFE,'*Part, name=PART-1\n');

% write nodal coordinates
fprintf(fidCPFE,'*Node\n');
for i=1:size(PeriodicNodes,1)
    fprintf(fidCPFE,'  %d,%13.10e,%13.10e,%13.10e\n',PeriodicNodes(i,:));
end

% write element connectivity table
fprintf(fidCPFE,'*Element, type=C3D4\n');
for i=1:size(elecon_new,1)
    fprintf(fidCPFE,'%6d,%6d,%6d,%6d,%6d \n',elecon_new(i,:));
end

% fprintf(fidCPFE,'*Element, type=S3, elset=crack_surface\n');
% for i=size(elecon_new,1)+1:size(elecon_new,1)+size(crack_face_elecon,1)
%     fprintf(fidCPFE,'%6d,%6d,%6d,%6d \n',[i, crack_face_elecon(i-size(elecon_new,1),:)]);
% end
%--master node set
MASTER_NODESET = sort([IntPair(1,:)'; Front]);
fprintf(fidCPFE,['*Nset, nset=MASTER_NODESET\n']);
numline = ceil(length(MASTER_NODESET)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',MASTER_NODESET((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',MASTER_NODESET((numline-1)*16+1:length(MASTER_NODESET)));
fprintf(fidCPFE,'\n');

%--slave node set
SLAVE_NODESET = sort([IntPair(2,:)'; Front]);
fprintf(fidCPFE,['*Nset, nset=SLAVE_NODESET\n']);
numline = ceil(length(SLAVE_NODESET)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',SLAVE_NODESET((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',SLAVE_NODESET((numline-1)*16+1:length(SLAVE_NODESET)));
fprintf(fidCPFE,'\n');


fprintf(fidCPFE,['*Elset, elset=slave_elset\n']);
numline = ceil(length(slave_elset)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',slave_elset((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',slave_elset((numline-1)*16+1:length(slave_elset)));
fprintf(fidCPFE,'\n');

fprintf(fidCPFE,['*Elset, elset=master_elset\n']);
numline = ceil(length(master_elset)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',master_elset((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',master_elset((numline-1)*16+1:length(master_elset)));
fprintf(fidCPFE,'\n');

% write grain sets
manual = 0; % manually override
if (manual == 1)
    numelset = 146;
else
    numelset = length(elset_phase);
    for i=1:numelset
        fprintf(fidCPFE,['*Elset, elset=SET-',num2str(i),'\n']);
        numline = ceil(length(elset_phase{i})/16);
        for j=1:numline-1
            fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',elset_phase{i}((j-1)*16+1:j*16));
        end
        fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',elset_phase{i}((numline-1)*16+1:length(elset_phase{i})));
        fprintf(fidCPFE,'\n');
    end
end


%--write sections
fprintf(fidCPFE,'** Sections\n');
for i=1:numelset
    fprintf(fidCPFE,['** Section: Section-',num2str(i),'-SET-',num2str(i),'\n']);
    fprintf(fidCPFE,['*Solid Section, elset=SET-',num2str(i),', controls=EC-1,material=ELSET',num2str(i),'_DAMAGE\n']);
    fprintf(fidCPFE,',\n');
end
fprintf(fidCPFE,'*End Part\n');

%--write Assembly
fprintf(fidCPFE,'*Assembly, name=Assembly\n');
fprintf(fidCPFE,'**\n');
fprintf(fidCPFE,'*Instance, name=PART-1-1, part=PART-1\n');
fprintf(fidCPFE,'*End Instance\n');

% write boundary condition sets

%--interface node set
INTNODEWITHDOUBLE = [IntPair(1,:)'; IntPair(2,:)'; ExtraNodes(:,1)];
fprintf(fidCPFE,['*Nset, nset=INTNODEWITHDOUBLE', ', instance=PART-1-1\n']);
numline = ceil(length(INTNODEWITHDOUBLE)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',INTNODEWITHDOUBLE((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',INTNODEWITHDOUBLE((numline-1)*16+1:length(INTNODEWITHDOUBLE)));
fprintf(fidCPFE,'\n');

%--front node set
fprintf(fidCPFE,'*Nset, nset=front, instance=PART-1-1\n');
numline = ceil(length(Front)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',Front((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',Front((numline-1)*16+1:length(Front)));
fprintf(fidCPFE,'\n');

%--face node sets
% x- face
fprintf(fidCPFE,'*Nset, nset=x-, instance=PART-1-1\n');
numline = ceil(length(leftwithcorner)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',leftwithcorner((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',leftwithcorner((numline-1)*16+1:length(leftwithcorner)));
fprintf(fidCPFE,'\n');
% x+ face
fprintf(fidCPFE,'*Nset, nset=x+, instance=PART-1-1\n');
numline = ceil(length(rightwithcorner)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',rightwithcorner((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',rightwithcorner((numline-1)*16+1:length(rightwithcorner)));
fprintf(fidCPFE,'\n');
% y- face
fprintf(fidCPFE,'*Nset, nset=y-, instance=PART-1-1\n');
numline = ceil(length(botwithcorner)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',botwithcorner((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',botwithcorner((numline-1)*16+1:length(botwithcorner)));
fprintf(fidCPFE,'\n');
% y+ face
fprintf(fidCPFE,'*Nset, nset=y+, instance=PART-1-1\n');
numline = ceil(length(topwithcorner)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',topwithcorner((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',topwithcorner((numline-1)*16+1:length(topwithcorner)));
fprintf(fidCPFE,'\n');
% z- face
fprintf(fidCPFE,'*Nset, nset=z-, instance=PART-1-1\n');
numline = ceil(length(backwithcorner)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',backwithcorner((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',backwithcorner((numline-1)*16+1:length(backwithcorner)));
fprintf(fidCPFE,'\n');
% z+ face
fprintf(fidCPFE,'*Nset, nset=z+, instance=PART-1-1\n');
numline = ceil(length(frontwithcorner)/16);
for j=1:numline-1
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',frontwithcorner((j-1)*16+1:j*16));
end
fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',frontwithcorner((numline-1)*16+1:length(frontwithcorner)));
fprintf(fidCPFE,'\n');
% node set for each grain
for i=1:numelset
    allNodes = unique(elecon_new(elset_phase{i}(:), 2:end));
    elsetName = ['grain', num2str(i)];
    fprintf(fidCPFE,['*Nset, nset=', elsetName, ',instance=PART-1-1\n']);
    numline = ceil(length(allNodes)/16);
    for j=1:numline-1
        fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d\n',allNodes((j-1)*16+1:j*16));
    end
    fprintf(fidCPFE,'%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d,%5d',allNodes((numline-1)*16+1:length(allNodes)));
    fprintf(fidCPFE,'\n');
end



% corner node set
fprintf(fidCPFE,'*Nset, nset=corner,instance=PART-1-1\n');
fprintf(fidCPFE,'%d, %d, %d, %d, %d, %d, %d, %d\n',CORNERS);
% all element set
fprintf(fidCPFE,'*Nset, nset=all, internal, instance=PART-1-1, generate\n');
fprintf(fidCPFE,'%d, %d, %d\n',[1,length(PeriodicNodes),1]);

fprintf(fidCPFE,'*End Assembly\n');

% write element controls and amplitude
fprintf(fidCPFE,'** ELEMENT CONTROLS\n');
fprintf(fidCPFE,'*Section Controls, name=EC-1, hourglass=ENHANCED\n');
fprintf(fidCPFE,'1., 1., 1.\n');
fprintf(fidCPFE,'*Amplitude, name=AMP-1\n');
fprintf(fidCPFE,'             0.,              0.,            0.25,              1.,             0.5,              0.\n');
% fprintf(fidCPFE,'             1.,              0.\n');

%--write materials
fprintf(fidCPFE,'**\n'); 
fprintf(fidCPFE,'** MATERIALS\n');
fprintf(fidCPFE,'**\n'); 
for i=1:numelset
    fprintf(fidCPFE,['*Material, name=ELSET',num2str(i),'_DAMAGE\n']);
    if (pbc_flag == 1)
        fprintf(fidCPFE,'*Expansion, type=ANISO\n');
        fprintf(fidCPFE,'0, 0.5, -1, 0, 0, 0\n');
    end
    fprintf(fidCPFE,'*Depvar\n');
    if (manual == 1)
        fprintf(fidCPFE,'    484,\n');
    else
        fprintf(fidCPFE,'    471,\n');
    end
    fprintf(fidCPFE,'*User Material, constants=2\n');
    fprintf(fidCPFE,'1.,1.\n');
end

%--write interaction properties
fprintf(fidCPFE,'** INTERACTION PROPERTIES\n');
fprintf(fidCPFE,'*Surface Interaction, name=IntProp-1\n');
fprintf(fidCPFE,'1.,\n');
fprintf(fidCPFE,'*Friction\n');
fprintf(fidCPFE,'0.,\n');
fprintf(fidCPFE,'*Surface Behavior, penalty\n');

%--write boundary conditions
% fixed B.C.
fprintf(fidCPFE,'** Fixed Constraints\n');
fprintf(fidCPFE,'** BOUNDARY CONDITIONS\n');
fprintf(fidCPFE,'*Boundary\n');
if (pbc_flag == 1)
    fprintf(fidCPFE,'corner, 1, 1\n');
    fprintf(fidCPFE,'corner, 2, 2\n');
    fprintf(fidCPFE,'corner, 3, 3\n');
else
    fprintf(fidCPFE,'** Name: fix_x Type: Displacement/Rotation\n');
    fprintf(fidCPFE,'*Boundary\n');
    fprintf(fidCPFE,'x-, 1, 1\n');
    fprintf(fidCPFE,'** Name: fix_y Type: Displacement/Rotation\n');
    fprintf(fidCPFE,'*Boundary\n');
    fprintf(fidCPFE,'y-, 2, 2\n');
    fprintf(fidCPFE,'** Name: fix_z Type: Displacement/Rotation\n');
    fprintf(fidCPFE,'*Boundary\n');
    fprintf(fidCPFE,'z-, 3, 3\n');
end


if (pbc_flag == 1)
    %--predefined temperature fields
    fprintf(fidCPFE,'** PREDEFINED FIELDS\n');
    fprintf(fidCPFE,'** Name: initial_temp   Type: Temperature\n');
    fprintf(fidCPFE,'*Initial Conditions, type=TEMPERATURE\n');
    fprintf(fidCPFE,'all, 0.\n');
end



%--write interactions
fprintf(fidCPFE,'** INTERACTIONS\n');
fprintf(fidCPFE,'** Interaction: Int-1\n');
fprintf(fidCPFE,'*Contact\n');
fprintf(fidCPFE,'*Contact Inclusions, ALL EXTERIOR\n');
fprintf(fidCPFE,'*Contact Property Assignment\n');
fprintf(fidCPFE,' ,  , IntProp-1\n');

%--write step 1
fprintf(fidCPFE,'** STEP: Step-1\n');
fprintf(fidCPFE,'*Step, name=Step-1, nlgeom=NO, inc=20000\n');
fprintf(fidCPFE,'*Static\n');
fprintf(fidCPFE,'1e-03, 0.5, 1e-09, 0.02\n');

if (pbc_flag ~= 1)
    %--boundary condition in step1
    fprintf(fidCPFE,'** BOUNDARY CONDITIONS\n');
    fprintf(fidCPFE,'** Name: disp Type: Displacement/Rotation\n');
    fprintf(fidCPFE,'*Boundary, amplitude=AMP-1\n');
    fprintf(fidCPFE,'z+, 3, 3, 0.01\n');
    fprintf(fidCPFE,'** Name: fix_rot1 Type: Displacement/Rotation\n');
    fprintf(fidCPFE,'*Boundary\n');
    fprintf(fidCPFE,'z-, 4, 4\n');
    fprintf(fidCPFE,'** Name: fix_rot2 Type: Displacement/Rotation\n');
    fprintf(fidCPFE,'*Boundary\n');
    fprintf(fidCPFE,'z-, 5, 5\n');
    fprintf(fidCPFE,'** Name: fix_rot3 Type: Displacement/Rotation\n');
    fprintf(fidCPFE,'*Boundary\n');
    fprintf(fidCPFE,'z-, 6, 6\n');
end

%--predefined temperature fields
if (pbc_flag == 1)
    fprintf(fidCPFE,'** PREDEFINED FIELDS\n');
    fprintf(fidCPFE,'** Name: heat_up   Type: Temperature\n');
    fprintf(fidCPFE,'*TEMPERATURE\n');
    fprintf(fidCPFE,'all, 0.0025\n');
end

%--write controls
fprintf(fidCPFE,'** CONTROLS\n');
fprintf(fidCPFE,'*Controls, reset\n');
fprintf(fidCPFE,'*Controls, parameters=time incrementation\n');
fprintf(fidCPFE,'150, 200, , 250, , , , 50, , , \n');

%--write the rest stuff
fprintf(fidCPFE,'*Output, field\n');
fprintf(fidCPFE,'*Node Output\n');
fprintf(fidCPFE,'CF, RF, U\n');
fprintf(fidCPFE,'*Element Output, directions=YES\n');
fprintf(fidCPFE,'COORD, IVOL, LE, PE, PEEQ, PEMAG, S, SDV76, SDV77, SDV78, SDV79, SDV80, SDV81\n');
fprintf(fidCPFE,'** HISTORY OUTPUT: H-Output-1\n');
fprintf(fidCPFE,'*Output, history, variable=PRESELECT\n');
fprintf(fidCPFE,'*End Step\n');

fprintf("Time to write Abaqus input file:");
toc

end
