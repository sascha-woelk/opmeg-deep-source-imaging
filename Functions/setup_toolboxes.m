function setup_toolboxes(toolbox, toolbox_folder)
% Adds the required toolboxes to the MATLAB path.

spm_path         = fullfile(toolbox_folder, 'spm');
torso_tools_path = fullfile(toolbox_folder, 'torso_tools');
hbf_lc_path      = fullfile(toolbox_folder, 'hbf_lc_p');
iso2mesh_path    = fullfile(toolbox_folder, 'iso2mesh');
ft_path          = fullfile(toolbox_folder, 'fieldtrip');
gifti_path       = fullfile(toolbox_folder, 'gifti');
brewer_path      = fullfile(toolbox_folder, 'brewermap');

switch toolbox
    case 'spm'
        if isempty(which('spm'))
            addpath(spm_path);
            spm('defaults', 'eeg');
            spm_jobman('initcfg');
            fprintf('SPM environment loaded\n');
        end
        spm('createintwin');
        if isempty(which('hbf_SetPaths'))
            addpath(hbf_lc_path);
            hbf_SetPaths;
            fnames  = {'hbf_LFM_B_LC_xyz', 'hbf_Phiinf_xyz', 'hbf_Binf_xyz'};
            exts    = {'m', 'p'};
            dir_in  = fullfile(hbf_lc_path, 'hbf_calc', 'private');
            dir_out = fullfile(torso_tools_path, 'private');
            for ii = 1:numel(fnames)
                for jj = 1:numel(exts)
                    fin  = spm_file(fnames{ii}, 'ext', exts{jj}, 'path', dir_in);
                    fout = spm_file(fin, 'path', dir_out);
                    copyfile(fin, fout);
                end
            end
        end
        if isempty(which('tt_add_bem')),  addpath(torso_tools_path); end
        if isempty(which('mesh2vol')),     addpath(iso2mesh_path);    end

    case 'ft'
        if isempty(which('ft_defaults'))
            addpath(ft_path);
            ft_defaults;
        end
        if isempty(which('gifti')),      addpath(gifti_path);   end
        if isempty(which('mesh2vol')),   addpath(iso2mesh_path); end
        if isempty(which('hbf_SetPaths'))
            addpath(hbf_lc_path);
            hbf_SetPaths;
        end
        if isempty(which('brewermap')), addpath(brewer_path); end

    otherwise
        error('Unknown toolbox "%s". Use ''ft'' or ''spm''.', toolbox);
end
end
