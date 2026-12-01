% Writes the sonication parameters/results table as LaTeX.
%
% @INPUTS
%   cTable:  (5*nPatients) x nSonications matrix from generateTableExport.
%            Rows per patient: power (W), duration (s), simulated pressure (Pa),
%            simulated temperature rise, MR-measured temperature rise.
%            NaN entries are printed as blank cells.
%   outFile: (optional) .tex file to write. If omitted, prints to the
%            command window.
%
% @OPTIONS (name-value)
%   PressureScale: Multiplier applied to the pressure row. Default 1e-6, which
%                  converts the Pa values in cTable (maxP) to MPa.
%   PatientLabels: Labels for the patient column. Default 1..nPatients.

function writeSonicationTable(cTable, outFile, opts)
    arguments
        cTable (:,:) double
        outFile {mustBeText} = ''
        opts.PressureScale (1,1) double = 1e-6
        opts.PatientLabels = []
    end

    [nRows, nSon] = size(cTable);
    if mod(nRows, 5) ~= 0
        error('writeSonicationTable:badSize', ...
            'cTable must have 5 rows per patient; got %d rows.', nRows);
    end
    nPat = nRows / 5;

    if isempty(opts.PatientLabels)
        labels = arrayfun(@num2str, 1:nPat, 'UniformOutput', false);
    else
        labels = cellstr(string(opts.PatientLabels));
        if numel(labels) ~= nPat
            error('writeSonicationTable:badLabels', ...
                'PatientLabels has %d entries but there are %d patients.', numel(labels), nPat);
        end
    end

    measures = { ...
        'Power (W)',                           '%.0f'; ...
        'Duration (s)',                        '%.0f'; ...
        'Simulated pressure (MPa)',            '%.2f'; ...
        'Simulated $\Delta T$ ($^\circ$C)',    '%.2f'; ...
        'Measured $\Delta T$ ($^\circ$C)',     '%.2f'};

    sonHeader = strjoin(arrayfun(@(k) sprintf('\\textbf{%d}', k), 1:nSon, 'UniformOutput', false), ' & ');

    L = {};
    L{end+1} = '\begin{table}[p]';
    L{end+1} = '\centering';
    L{end+1} = ['\caption{\hl{\textbf{Sonication parameters and results for each patient.} ' ...
        'Power, duration, simulated focal pressure, simulated temperature rise, and MR-measured ' ...
        'temperature rise are reported for each sonication. As in Figure}~\ref{fig:sim vs MR}\hl{, ' ...
        'temperature values are taken from the third MR time point. Blank cells indicate ' ...
        'unavailable sonications.}}'];
    L{end+1} = '\label{tab:sonication_results}';
    L{end+1} = '\tiny';
    L{end+1} = '\setlength{\tabcolsep}{1.8pt}';
    L{end+1} = '\renewcommand{\arraystretch}{0.88}';
    L{end+1} = sprintf('\\begin{tabular}{@{}cc*{%d}{r}@{}}', nSon);
    L{end+1} = '\toprule';
    L{end+1} = sprintf('\\multirow{2}{*}{\\textbf{Patient}} & \\multirow{2}{*}{\\textbf{Measure}} & \\multicolumn{%d}{c}{\\textbf{Sonication}} \\\\', nSon);
    L{end+1} = sprintf('\\cmidrule(lr){3-%d}', nSon + 2);
    L{end+1} = ['& & ' sonHeader ' \\'];
    L{end+1} = '\midrule';

    for ii = 1:nPat
        block = cTable((ii-1)*5+1 : ii*5, :);
        block(3, :) = block(3, :) * opts.PressureScale;
        for m = 1:5
            cells = cell(1, nSon);
            for k = 1:nSon
                if isnan(block(m, k))
                    cells{k} = '';
                else
                    cells{k} = sprintf(measures{m, 2}, block(m, k));
                end
            end
            if m == 1
                prefix = sprintf('\\multirow{5}{*}{%s} & %s & ', labels{ii}, measures{m, 1});
            else
                prefix = sprintf(' & %s & ', measures{m, 1});
            end
            L{end+1} = [prefix strjoin(cells, ' & ') ' \\'];
        end
        if ii < nPat
            L{end+1} = '\midrule';
        end
    end

    L{end+1} = '\bottomrule';
    L{end+1} = '\end{tabular}';
    L{end+1} = '\end{table}';

    outFile = char(outFile);
    if isempty(outFile)
        fid = 1;
    else
        fid = fopen(outFile, 'w');
        if fid < 0
            error('writeSonicationTable:openFailed', 'Could not open %s for writing.', outFile);
        end
        closeFile = onCleanup(@() fclose(fid));
    end
    for k = 1:numel(L)
        fprintf(fid, '%s\n', L{k});
    end
end
