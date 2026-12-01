% Function to grab filenames containing a specific string, in a specific path
% INPUTS:
%   path    Full path, e.g. '/v/raid10/human_data/190702/'
%   str     String, e.g. 'Run'
%   ext     File extension, e.g. 'dat'. If not provided assumes .dat
%   dummy   Dummy input to read everything with 'str', i.e., disregard any
%           extension. Make dummy a character 'd' 'dummy'.
%           If dummy is a 1x2 vector, e.g. [1 2], only look for str in that
%           part of the file name. E.g. you want to find all files starting
%           with 5-... but not get 6-5-... only look in [1 2].
% 
% OUTPUT
%   MRfiles
%
% NOTE:
% If 2 inputs, only reads .dat files
% If 3 inputs, reads only reads 'ext' file types
% If 4 inputs, reads all types including folders
%
% [MRfiles] = grabFiles(path,str,ext)
% [MRfiles] = grabFiles(pwd,'SoS')
% [MRfiles] = grabFiles(pwd,'kspace','mat')
% [MRfiles] = grabFiles(pwd,'kspace','mat')
% [MRfiles] = grabFiles(pwd,'5-','raw',[1 2])
 
 
function [MRfiles] = grabFiles(path,str,ext,dummy)

files = dir(path);
filenum = 1;
MRfiles = {};

if nargin==2
    for iter = 1:length(files)
        if any(strfind(files(iter).name,str))
            if strcmp(files(iter).name(end-2:end), 'dat') % Only read .dat files
                MRfiles{filenum} = files(iter).name;
                filenum = filenum + 1;
            end
        end
    end
elseif nargin==3
    for iter = 1:length(files)
        if any(strfind(files(iter).name,str))
            if strcmp(files(iter).name(end-2:end), ext) % Only read .ext files
                MRfiles{filenum} = files(iter).name;
                filenum = filenum + 1;
            end
        end
    end
elseif nargin==4
    
    if ischar(dummy) % "Regular" case
        %     if nargin==2
        %         for iter = 1:length(files)
        %             if any(strfind(files(iter).name,str))
        %                 if strcmp(files(iter).name(end-2:end), 'dat') % Only read .dat files
        %                     MRfiles{filenum} = files(iter).name;
        %                     filenum = filenum + 1;
        %                 end
        %             end
        %         end
        %     elseif nargin==3
        %         for iter = 1:length(files)
        %             if any(strfind(files(iter).name,str))
        %                 if strcmp(files(iter).name(end-2:end), ext) % Only read .ext files
        %                     MRfiles{filenum} = files(iter).name;
        %                     filenum = filenum + 1;
        %                 end
        %             end
        %         end
        %     elseif nargin==4
        for iter = 1:length(files)
            if any(strfind(files(iter).name,str))
                %if strcmp(files(iter).name(end-2:end), ext) % Only read .ext files
                MRfiles{filenum} = files(iter).name;
                filenum = filenum + 1;
                %end
            end
        end
        %   end
    else % 'dummy' is a vector so only look at those positions
        %     if nargin==2
        %         for iter = 1:length(files)
        %             if length(files(iter).name)>=dummy(2)
        %                 if any(strfind(files(iter).name(dummy),str))
        %                     if strcmp(files(iter).name(end-2:end), 'dat') % Only read .dat files
        %                         MRfiles{filenum} = files(iter).name;
        %                         filenum = filenum + 1;
        %                     end
        %                 end
        %             end
        %         end
        %     elseif nargin==3
        %         for iter = 1:length(files)
        %             if length(files(iter).name)>=dummy(2)
        %                 if any(strfind(files(iter).name(dummy),str))
        %                     if strcmp(files(iter).name(end-2:end), ext) % Only read .ext files
        %                         MRfiles{filenum} = files(iter).name;
        %                         filenum = filenum + 1;
        %                     end
        %                 end
        %             end
        %         end
        %     elseif nargin==4
        for iter = 1:length(files)
            if length(files(iter).name)>=dummy(2)
                if any(strfind(files(iter).name(dummy),str))
                    %if strcmp(files(iter).name(end-2:end), ext) % Only read .ext files
                    MRfiles{filenum} = files(iter).name;
                    filenum = filenum + 1;
                    %end
                end
            end
        end
    end
end

MRfiles=MRfiles';