% Program to convert zebulon input file to abaqus input file
% nodal tables, element connectivity table and element sets are preserved

% copyright: Damin Xia

clear; clc;

% Define tolerance here: number of digits to be round to
global tolerance;
tolerance = 12;

%===============================
% File openning and read input
%===============================

% Open the original input file that DOES NOT yet contain periodic boundaries
file =  'base_bicrystal.inp';
%file = './Merge_9RVE_Hex.inp';
fid = fopen(file);

% Read in element connectivity table, node table and element set info
% Depending on different source of inputs (e.g. ABAQUS, Gmsh), this part
% needs to be modified
[elecon, PeriodicNodes, elset_phase] = ReadInput(fid);

% manuallt overide elset_phase
elset_phase{1} = [1:11778];
elset_phase{2} = [11779:29938];



%===============================
% Convert to Zebulon format
%===============================
% open file to write
fid_zeb = fopen('./base_bicrystal.geof','w');
% write header
fprintf(fid_zeb,'***geometry\n');
% moving the cube
moving = 0.5;
PeriodicNodes(:,4) = PeriodicNodes(:,4) - moving;
% write nodal table
fprintf(fid_zeb, '**node\n');
fprintf(fid_zeb, '%d  %d\n', [size(PeriodicNodes, 1), size(PeriodicNodes, 2)-1]);
for i = 1:length(PeriodicNodes)
    fprintf(fid_zeb, '%d  %f  %f  %f\n', PeriodicNodes(i,:));
end
% write elecon
fprintf(fid_zeb, '**element\n');
fprintf(fid_zeb, '%d\n', length(elecon));
for i = 1:length(elecon)
    fprintf(fid_zeb, '%d c3d4 %d %d %d %d \n', elecon(i,:));
end
% for i = 1:length(elecon)
%     fprintf(fid_zeb, '%d c3d20 %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n', elecon(i,:));
% end
% write element sets
fprintf(fid_zeb, '***group\n');
for i = 1:length(elset_phase)
    numline = ceil(length(elset_phase{i}(:))/21);
    fprintf(fid_zeb, ['**elset grain', num2str(i), '\n']);
    for j=1:numline-1
        fprintf(fid_zeb,'%5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d\n',elset_phase{i}((j-1)*21+1:j*21));
    end
    fprintf(fid_zeb,'%5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d %5d\n',elset_phase{i}((numline-1)*21+1:length(elset_phase{i})));
    fprintf(fid_zeb,'\n');
end
fprintf(fid_zeb, '***return');


%--------------------------------FUNCTION 1--------------------------------

function [elecon, PeriodicNodes, elset_phase] = ReadInput(inputID)

    global tolerance
    
    %===============================
    % Read element sets information
    %===============================

    % gmsh only generates elset in total form 

    numelset=0;
    elset_phase={};
    % read element set information and write elecon to file
    eleconFile =  './elecon.txt';
    fidw2 = fopen(eleconFile,'w');

    tline = fgetl(inputID);
    count = 0;
    while  ~feof(inputID)
        tline = fgetl(inputID);
        while strncmp(tline,'*Element, type=C3D4', 19) == 1
            numelset=numelset+1;
            tline = fgetl(inputID);
            elset_temp =[];
            while strncmp(tline,'*',1) == 0
                count = count + 1;
                elecon_temp = str2num(tline);
                fprintf(fidw2,'%s \n',tline);
                elset_temp = [elset_temp, elecon_temp(1)];
                tline = fgetl(inputID);
            end
            elset_phase(numelset)= {elset_temp};
        end     
    end
    elset_phase = elset_phase';    
    frewind(inputID);

    % load element connectivity table into array
    load('./elecon.txt')
    % elecon(:,1) = [1:size(elecon,1)]';
    % writematrix(elecon,'../elecon.txt')

    % Renumber the elements s.t they start from 1
    eleconstart = elecon(1,1);
    for i=1:numelset
        elset_phase{i}(:) = elset_phase{i}(:) -eleconstart + 1;
    end
    elecon(:,1) = [1:size(elecon,1)];

    %=============================
    % Read nodal information
    %=============================

    % Read each line from the input file until the *Node line is reached
    tline = fgetl(inputID); 
    while strcmp(strtrim(tline),'*Node') == 0
        tline = fgetl(inputID);
    end

    % Write the nodes file for each of the nodes in the structure
    nodesfile = './PeriodicNodes.txt';
    fidw = fopen(nodesfile,'w');

    % Write to PeriodicNodes.txt file first
    tline = fgetl(inputID);
    fprintf(fidw,'%s \n',tline);
    while strncmp(tline,'*',1) == 0
        tline = fgetl(inputID);
        if strncmp(tline,'*',1) == 0
            fprintf(fidw,'%s \n',tline);
        end
    end

    % load node information into array
    load('./PeriodicNodes.txt')
    PeriodicNodes = round(PeriodicNodes,tolerance); % avoid tiny difference

    % Renumbering the node if they are not continous
    flag_renum = 0;
    if (PeriodicNodes(end,1) ~= size(PeriodicNodes,1))
        disp('WARNING: Node numbering is NOT continous, renumbering is performed')
        PeriodicNodes_old = PeriodicNodes(:,1);
        PeriodicNodes(:,1) = 1:size(PeriodicNodes,1);
        flag_renum = 1;
    else
        disp('Node numbering is continous')
        flag_renum = 0;
    end

end



