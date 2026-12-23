function valueType = chooseExportValueType(choice, trainEffective, lastStep, outputKind)
%CHOOSEEXPORTVALUETYPE ps_plot series exported as displacement time series.
%   VALUETYPE = phase_stamps.chooseExportValueType(CHOICE,
%   TRAINEFFECTIVE, LASTSTEP, OUTPUTKIND) returns:
%     'v-d'   for CHOICE 'dem' (only the DEM error removed);
%     'v-do'  for 'standard' (DEM error and orbit ramps removed);
%     'v-dao' for 'corrected' with an effective TRAIN correction;
%     'v-dso' for 'corrected' without TRAIN, once StaMPS step 8 has run
%             (spatially correlated look-angle error also removed).
%   For OUTPUTKIND 'wrapped' it returns ''. Other cases raise an error.
choice = char(string(choice));
outputKind = char(string(outputKind));
if strcmp(outputKind,'wrapped')
    valueType = '';
    return
end
if ~strcmp(outputKind,'unwrapped')
    error('PHASE_StaMPS:exportOutputKind','Unsupported phase output: %s',outputKind);
end
switch choice
    case 'dem'
        valueType = 'v-d';
    case 'standard'
        valueType = 'v-do';
    case 'corrected'
        if trainEffective
            valueType = 'v-dao';
        elseif lastStep >= 8
            valueType = 'v-dso';
        else
            error('PHASE_StaMPS:correctionUnavailable', ...
                'Corrected export requires available TRAIN or completed StaMPS Step 8.');
        end
    otherwise
        error('PHASE_StaMPS:exportChoice','Unsupported export choice: %s',choice);
end
end
