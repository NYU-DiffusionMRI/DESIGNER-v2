"""Input handling for designer: read series metadata, merge inputs into the working image, and build the shell table."""

import json
import os
from pathlib import Path


def splitext_(path):
    import os

    for ext in [".tar.gz", ".tar.bz2", ".nii.gz"]:
        if path.endswith(ext):
            return path[: -len(ext)], path[-len(ext) :]
    return os.path.splitext(path)


def te_to_seconds(te: float) -> float:
    """
    Return an echo time given in seconds or milliseconds, in seconds.

    Real echo times (about 10-200 ms) never overlap in the two units, so values
    above 1 are taken as milliseconds.
    """
    return te / 1000 if te > 1 else te


def read_sidecar_echo_time(json_path: str) -> float | None:
    """
    Return EchoTime from a BIDS .json sidecar, in seconds.

    Args:
        json_path: Path of the sidecar (may not exist)

    Returns:
        The echo time in seconds, or None if there is no sidecar or no EchoTime in it
    """
    if not os.path.exists(json_path):
        return None
    echo_time = json.loads(Path(json_path).read_text()).get("EchoTime")
    return None if echo_time is None else te_to_seconds(float(echo_time))


# determine the type and number of input datasets
def get_input_info(input, fslbval, fslbvec, bids):
    """
    Input: This function takes in the user input along with gradient and BIDS sidecar, if they exist.
    Output: A dictionary containing the input file paths, file names, extensions, gradient table path, json path, and the paths of any data that should accompany the inputs
    """

    import os

    from mrtrix3 import MRtrixError, app, image

    # split input datasets that are separated by commas
    UserCpath = input.rsplit(",")
    DWIlist = [os.path.realpath(i) for i in UserCpath]

    # determine if the input DWI is in dicom format (directory inputs are assumed dicom)
    isdicom = False
    for i in DWIlist:
        if not os.path.exists(i):
            print("cannot find input " + i)
            quit()
        if os.path.isdir(i):
            format = image.Header(i).format()
            if format == "DICOM":
                isdicom = True
            else:
                raise MRtrixError("input is a directory but does not contain DICOMs, quitting")

    # split dwi into file name and ext for each comma separated input
    DWIflist = [splitext_(i) for i in DWIlist]
    DWInlist = [i[0] for i in DWIflist]
    DWIext = [i[1] for i in DWIflist]

    # if the paths to gradients are not specified by the user, assume they are using BIDS convention
    if not fslbval:
        bvallist = [i + ".bval" for i in DWInlist]
    else:
        UserBvalpath = fslbval.rsplit(",")
        bvallist = [os.path.realpath(i) for i in UserBvalpath]
    if not fslbvec:
        bveclist = [i + ".bvec" for i in DWInlist]
    else:
        UserBvecpath = fslbvec.rsplit(",")
        bveclist = [os.path.realpath(i) for i in UserBvecpath]

    if not bids:
        bidslist = [i + ".json" for i in DWInlist]
    else:
        UserBidspath = bids.rsplit(",")
        bidslist = [os.path.realpath(i) for i in UserBidspath]

    bshapelist = [i + ".bshape" for i in DWInlist]
    telist = [i + ".echotime" for i in DWInlist]
    try:
        for i in bshapelist:
            if not os.path.exists(i):
                bshapelist = None
                break
        for i in telist:
            if not os.path.exists(i):
                telist = None
                break
    except Exception:
        bshapelist = None
        telist = None

    # if the user provides the path to phases
    try:
        phase_cpath = app.ARGS.phase.rsplit(",")
        phase_list = [os.path.realpath(i) for i in phase_cpath]
        phase_flist = [splitext_(i) for i in phase_list]
        phase_nlist = [i[0] for i in phase_flist]
        phase_ext = [i[1] for i in phase_flist]
    except Exception:
        phase_nlist = None
        phase_ext = None

    dwi_metadata = {
        "isdicom": isdicom,
        "dwi_ext": DWIext,
        "bvecs": bveclist,
        "bvals": bvallist,
        "dwi_list": DWInlist,
        "phase_list": phase_nlist,
        "phase_ext": phase_ext,
        "bidslist": bidslist,
        "bshapelist": bshapelist,
        "telist": telist,
    }

    return dwi_metadata


def convert_pe_dir_to_ijk(args_pe_dir):
    """
    Converts phase encoding information supplied manually or in the BIDS json into ijk format
    Input: phase encoding argument
    Ouput: phase encoding in ijk convention
    """
    from mrtrix3 import MRtrixError

    avail_pe_dirs = [
        None,
        "1",
        "-1",
        "2",
        "-2",
        "3",
        "-3",
        "i",
        "i-",
        "j",
        "j-",
        "k",
        "k-",
        "LR",
        "RL",
        "AP",
        "PA",
        "IS",
        "SI",
    ]

    if args_pe_dir not in avail_pe_dirs:
        raise MRtrixError("unsupported PE direction - choose one of (1,i,LR,-1,i-, etc...")

    if args_pe_dir == "1":
        pe_dir_app = "i"
    elif args_pe_dir == "2":
        pe_dir_app = "j"
    elif args_pe_dir == "3":
        pe_dir_app = "k"
    elif args_pe_dir == "-1":
        pe_dir_app = "i-"
    elif args_pe_dir == "-2":
        pe_dir_app = "j-"
    elif args_pe_dir == "-3":
        pe_dir_app = "k-"
    elif args_pe_dir == "RL":
        pe_dir_app = "i-"
    elif args_pe_dir == "LR":
        pe_dir_app = "i"
    elif args_pe_dir == "AP":
        pe_dir_app = "j-"
    elif args_pe_dir == "PA":
        pe_dir_app = "j"
    elif args_pe_dir == "IS":
        pe_dir_app = "k"
    elif args_pe_dir == "SI":
        pe_dir_app = "k-"
    elif args_pe_dir == "i":
        pe_dir_app = "i"
    elif args_pe_dir == "j":
        pe_dir_app = "j"
    elif args_pe_dir == "k":
        pe_dir_app = "k"
    elif args_pe_dir == "i-":
        pe_dir_app = "i-"
    elif args_pe_dir == "j-":
        pe_dir_app = "j-"
    elif args_pe_dir == "k-":
        pe_dir_app = "k-"
    else:
        pe_dir_app = None

    return pe_dir_app


def convert_to_float(frac_str):
    try:
        return float(frac_str)
    except ValueError:
        num, denom = frac_str.split("/")
        try:
            leading, num = num.split(" ")
            whole = float(leading)
        except ValueError:
            whole = 0
        frac = float(num) / float(denom)
        return whole - frac if whole < 0 else whole + frac


def convert_input_data(dwi_metadata):
    """
    convert input data to .mif mrtrix format
    concatenates all inputs along 4th dimension

    """
    import inspect
    import json
    import os
    import warnings

    import numpy as np
    from colorama import Fore
    from mrtrix3 import MRtrixError, app, image, run

    from designer2.utils import get_bids_total_readout_time

    caller = os.path.basename(inspect.stack()[-1].filename)

    miflist = []
    phaselist = []
    idxlist = []
    telist = []
    bshapelist = []
    dwi_ind_size = [[0, 0, 0, 0]]

    te_per_series = []
    pf_per_series = []
    ped_per_series = []
    readout_per_series = []

    dwi_n_list = dwi_metadata["dwi_list"]
    isdicom = dwi_metadata["isdicom"]
    bveclist = dwi_metadata["bvecs"]
    bvallist = dwi_metadata["bvals"]
    dwi_ext = dwi_metadata["dwi_ext"]
    phase_n_list = dwi_metadata["phase_list"]
    phase_ext = dwi_metadata["phase_ext"]
    bshapelist_input = dwi_metadata["bshapelist"]
    telist_input = dwi_metadata["telist"]
    bidslist = dwi_metadata["bidslist"]

    stride_info = run.command('mrinfo -strides "%s%s"' % (dwi_n_list[0], dwi_ext[0]))
    orig_stride = ",".join(stride_info.stdout.strip().split(" "))
    temp = orig_stride.split(",")
    orig_stride_3dim = ",".join(temp[:-1])
    dwi_metadata["stride"] = orig_stride
    dwi_metadata["stride_3dim"] = orig_stride_3dim

    orient = None
    if os.path.exists(bidslist[0]):
        bids = [json.loads(Path(i).read_text()) for i in bidslist]
        for i in bids:
            if "ImageOrientationPatientDICOM" in i:
                orient = i["ImageOrientationPatientDICOM"]
                orient = [round(o) for o in orient]
                if orient == [1, 0, 0, 0, 0, -1]:
                    orient = "coronal"
                    # stride=-'-1,-3,+2,+4'
                if orient == [1, 0, 0, 0, 1, 0]:
                    orient = "axial"
                    # stride='-1,+2,+3,+4'
                if orient == [0, 1, 0, 0, 0, -1]:
                    orient = "sagittal"
                    # stride='+3,-1,+2,+4'
                dwi_metadata["orientation"] = orient

    if not orient:
        print("... no bids files or image orientation key identified")
        stride_list = [x for x in orig_stride.split(",")]
        if "3" in stride_list[0]:
            orient = "sagittal"
            print("Assuming orientation is sagittal based on strides")
        if "3" in stride_list[1]:
            orient = "coronal"
            print("Assuming orientation is coronal based on strides")
        if "3" in stride_list[2]:
            orient = "axial"
            print("Assuming orientation is axial based on strides")
        dwi_metadata["orientation"] = orient

    if caller == "designer":
        if orient != "axial":
            warnings.warn(
                Fore.RED
                + "[WARNING] Image orientation is not axial, so eddy will not work on this data!!"
            )

        # converting images to stride -1,2,3,4 to work with dwifslpreproc
        stride = "-1,+2,+3,+4"
    else:
        stride = orig_stride

    if caller == "designer":
        dwi_metadata["designer_stride"] = stride
        temp = stride.split(",")
        stride_3dim = ",".join(temp[:-1])
        dwi_metadata["designer_stride_3dim"] = stride_3dim

    if len(dwi_n_list) == 1:
        if not isdicom:
            if os.path.exists(bvallist[0]):
                if os.path.exists(bidslist[0]):
                    cmd = (
                        'mrconvert -strides "%s" -fslgrad "%s" "%s" -json_import "%s" "%s%s" "%s/dwi.mif"'
                        % (
                            stride,
                            bveclist[0],
                            bvallist[0],
                            bidslist[0],
                            "".join(dwi_n_list),
                            "".join(dwi_ext),
                            app.SCRATCH_DIR,
                        )
                    )
                    run.command(cmd)
                else:
                    print("... no bids files identified")
                    cmd = 'mrconvert -strides "%s" -fslgrad "%s" "%s" "%s%s" "%s/dwi.mif"' % (
                        stride,
                        bveclist[0],
                        bvallist[0],
                        "".join(dwi_n_list),
                        "".join(dwi_ext),
                        app.SCRATCH_DIR,
                    )
                    run.command(cmd)
            elif ~os.path.exists(bvallist[0]) and (".mif" in "".join(dwi_ext)):
                if os.path.exists(bidslist[0]):
                    cmd = 'mrconvert -strides "%s" "%s%s" -json_import "%s" "%s/dwi.mif"' % (
                        stride,
                        "".join(dwi_n_list),
                        "".join(dwi_ext),
                        bidslist[0],
                        app.SCRATCH_DIR,
                    )
                    run.command(cmd)
                else:
                    print("... no bids files identified")
                    cmd = 'mrconvert -strides "%s" "%s%s" "%s/dwi.mif"' % (
                        stride,
                        "".join(dwi_n_list),
                        "".join(dwi_ext),
                        app.SCRATCH_DIR,
                    )
                    run.command(cmd)
            else:
                raise MRtrixError(
                    "please make sure that inputs are either .nii files accompanied by corresponding .bval and .bvec files, or a .mif file with embedded gradient information"
                )
        else:
            cmd = 'mrconvert -strides "%s" "%s" "%s/dwi.mif"' % (
                stride,
                "".join(dwi_n_list),
                app.SCRATCH_DIR,
            )
            run.command(cmd)
        dwi_header = image.Header("%s/dwi.mif" % (app.SCRATCH_DIR))
        dwi_ind_size.append([int(s) for s in dwi_header.size()])
        readout_per_series.append(get_bids_total_readout_time(dwi_header.keyval()))

        if caller == "designer":
            if app.ARGS.pf:
                pf_per_series_app = convert_to_float(app.ARGS.pf)
                try:
                    pf_per_series_bids = dwi_header.keyval()["PartialFourier"]
                    if pf_per_series_app != pf_per_series_bids:
                        warnings.warn(
                            Fore.RED
                            + "[WARNING] User defined partial fourier factor does not match that found in bids json. Using user defined value"
                        )
                except Exception:
                    pass
                pf_per_series.append(pf_per_series_app)
            else:
                try:
                    pf_per_series.append(dwi_header.keyval()["PartialFourier"])
                except Exception as err:
                    raise MRtrixError(
                        "No partial fourier factor found in header, please specify manually"
                    ) from err

            if app.ARGS.pe_dir:
                pe_dir_app = app.ARGS.pe_dir
                pe_dir = convert_pe_dir_to_ijk(pe_dir_app)
                try:
                    ped_per_series_bids = dwi_header.keyval()["PhaseEncodingDirection"]
                    if ped_per_series_bids != pe_dir_app:
                        user_pe_dir = pe_dir
                        bids_pe_dir = ped_per_series_bids
                        print(f"user defined pe dir: {user_pe_dir}, bids pe dir: {bids_pe_dir}")
                        warnings.warn(
                            Fore.RED
                            + "[WARNING] User defined phase encoding direction does not match that found in bids json. Using user defined value"
                        )
                except Exception:
                    pass
                ped_per_series.append(pe_dir)
            else:
                try:
                    ped_per_series.append(dwi_header.keyval()["PhaseEncodingDirection"])
                except Exception as err:
                    raise MRtrixError(
                        "No phase encoding direction found in header, please specify manually"
                    ) from err

        if app.ARGS.echo_time:
            te_app = np.round(float(app.ARGS.echo_time), 3)
            te_per_series.append(te_app)
            try:
                te_per_series_bids = np.round(float(dwi_header.keyval()["EchoTime"]), 3)
                if te_per_series_bids != te_app:
                    user_te = te_app
                    bids_te = te_per_series_bids
                    print(f"user defined pe dir: {user_te}, bids pe dir: {bids_te}")
                    warnings.warn(
                        Fore.RED
                        + "[WARNING] User defined echo time does not match that found in bids json. Using user defined value"
                    )
            except Exception:
                pass
        else:
            try:
                te_per_series.append(np.round(float(dwi_header.keyval()["EchoTime"]), 3))
            except Exception:
                warnings.warn(
                    Fore.RED
                    + "[WARNING]... No echo time found in header, assuming 0 unless specifified by a .echotime file"
                )
                te_per_series.append(0)

    else:
        for idx, i in enumerate(dwi_n_list):
            if not isdicom:
                if os.path.exists(bvallist[idx]):
                    if os.path.exists(bidslist[idx]):
                        cmd = (
                            'mrconvert -strides "%s" -fslgrad "%s" "%s" -json_import "%s" "%s%s" "%s/dwi%s.mif"'
                            % (
                                stride,
                                bveclist[idx],
                                bvallist[idx],
                                bidslist[idx],
                                i,
                                dwi_ext[idx],
                                app.SCRATCH_DIR,
                                str(idx),
                            )
                        )
                        run.command(cmd)
                    else:
                        print("... no bids files identified for %s" % i)
                        cmd = 'mrconvert -strides "%s" -fslgrad "%s" "%s" "%s%s" "%s/dwi%s.mif"' % (
                            stride,
                            bveclist[idx],
                            bvallist[idx],
                            i,
                            dwi_ext[idx],
                            app.SCRATCH_DIR,
                            str(idx),
                        )
                        run.command(cmd)
                elif ~os.path.exists(bvallist[idx]) and (".mif" in dwi_ext[idx]):
                    if os.path.exists(bidslist[idx]):
                        cmd = 'mrconvert -strides "%s" "%s%s" -json_import "%s" "%s/dwi%s.mif"' % (
                            stride,
                            i,
                            dwi_ext[idx],
                            bidslist[idx],
                            app.SCRATCH_DIR,
                            str(idx),
                        )
                        run.command(cmd)
                    else:
                        print('... no bids files identified for "%s"' % i)
                        cmd = 'mrconvert -strides "%s" "%s%s" "%s/dwi%s.mif"' % (
                            stride,
                            i,
                            dwi_ext[idx],
                            app.SCRATCH_DIR,
                            str(idx),
                        )
                        run.command(cmd)
                else:
                    raise MRtrixError(
                        "please make sure that inputs are either .nii files accompanied by corresponding .bval and .bvec files, or a .mif file with embedded gradient information"
                    )
            else:
                cmd = 'mrconvert -strides "%s" "%s" "%s/dwi%s.mif"' % (
                    stride,
                    i,
                    app.SCRATCH_DIR,
                    str(idx),
                )
                run.command(cmd)
            dwi_header = image.Header("%s/dwi%s.mif" % (app.SCRATCH_DIR, str(idx)))
            dwi_ind_size.append([int(s) for s in dwi_header.size()])
            miflist.append('"%s/dwi%s.mif"' % (app.SCRATCH_DIR, str(idx)))
            readout_per_series.append(get_bids_total_readout_time(dwi_header.keyval()))

            if caller == "designer":
                if app.ARGS.pf:
                    pf_per_series_app = convert_to_float(app.ARGS.pf)
                    try:
                        pf_per_series_bids = dwi_header.keyval()["PartialFourier"]
                        if pf_per_series_app != pf_per_series_bids:
                            warnings.warn(
                                Fore.RED
                                + "[WARNING] User defined partial fourier factor does not match that found in bids json. Using user defined value"
                            )
                    except Exception:
                        pass
                    pf_per_series.append(pf_per_series_app)
                else:
                    try:
                        pf_per_series.append(dwi_header.keyval()["PartialFourier"])
                    except Exception as err:
                        raise MRtrixError(
                            "No partial fourier factor found in header, please specify manually"
                        ) from err

                if app.ARGS.pe_dir:
                    pe_dir_app = app.ARGS.pe_dir
                    pe_dir = convert_pe_dir_to_ijk(pe_dir_app)
                    try:
                        ped_per_series_bids = dwi_header.keyval()["PhaseEncodingDirection"]
                        if ped_per_series_bids != pe_dir_app:
                            user_pe_dir = pe_dir
                            bids_pe_dir = ped_per_series_bids
                            print(f"user defined pe dir: {user_pe_dir}, bids pe dir: {bids_pe_dir}")
                            warnings.warn(
                                Fore.RED
                                + "[WARNING] User defined phase encoding direction does not match that found in bids json. Using user defined value"
                            )
                    except Exception:
                        pass
                    ped_per_series.append(pe_dir)
                else:
                    try:
                        ped_per_series.append(dwi_header.keyval()["PhaseEncodingDirection"])
                    except Exception as err:
                        raise MRtrixError(
                            "No phase encoding direction found in header, please specify manually"
                        ) from err

            if app.ARGS.echo_time:
                te_app = [np.round(float(i), 3) for i in app.ARGS.echo_time.rsplit(",")]
                te_per_series.append(te_app[idx])
                try:
                    te_per_series_bids = np.round(float(dwi_header.keyval()["EchoTime"]), 3)
                    if te_per_series_bids != te_app[idx]:
                        user_te = te_app[idx]
                        bids_te = te_per_series_bids
                        print(f"user defined pe dir: {user_te}, bids pe dir: {bids_te}")
                        warnings.warn(
                            Fore.RED
                            + "[WARNING] User defined echo time does not match that found in bids json. Using user defined value"
                        )
                except Exception:
                    pass
            else:
                try:
                    te_per_series.append(np.round(float(dwi_header.keyval()["EchoTime"]), 3))
                except Exception:
                    warnings.warn(
                        Fore.RED
                        + "[WARNING]... No echo time found in header, assuming 0 unless specified by a .echotime file"
                    )
                    te_per_series.append(0)

        DWImif = " ".join(miflist)
        cmd = 'mrcat -axis 3 %s - | mrconvert -strides "%s" - "%s/dwi.mif"' % (
            DWImif,
            stride,
            app.SCRATCH_DIR,
        )
        run.command(cmd)

    try:
        if phase_n_list:
            if len(phase_n_list) == 1:
                run.command(
                    'mrconvert -strides "%s" "%s%s" "%s/phase.nii"'
                    % (stride, "".join(phase_n_list), "".join(dwi_ext), app.SCRATCH_DIR)
                )
            else:
                for idx, i in enumerate(phase_n_list):
                    run.command(
                        'mrconvert -strides "%s" "%s%s" "%s/phase%s.nii"'
                        % (stride, i, phase_ext[idx], app.SCRATCH_DIR, str(idx))
                    )
                    phaselist.append('"%s/phase%s.nii"' % (app.SCRATCH_DIR, str(idx)))
                run.command(
                    'mrcat -axis 3 %s - | mrconvert -strides "%s" - "%s/phase.nii"'
                    % (" ".join(phaselist), stride, app.SCRATCH_DIR)
                )
    except Exception as err:
        raise MRtrixError("No phase files found or phases are in an incompatible format") from err

    if app.ARGS.bshape:
        bshape = [float(i) for i in app.ARGS.bshape.rsplit(",")]
    else:
        bshape = [1] * len(dwi_metadata["dwi_list"])
    dwi_metadata["bshape"] = bshape
    bshape_per_series = dwi_metadata["bshape"]
    dwi_metadata["TE"] = te_per_series

    if caller == "designer" and len(set(te_per_series)) > 1 and not app.ARGS.rpe_te:
        raise MRtrixError(
            "If data has variable echo time and no RPE TE is specified, please use the -rpe_te flag to specify the RPE TE"
        )

    if not all(x == ped_per_series[0] for x in ped_per_series):
        raise MRtrixError(
            "input series have different phase encoding directions, series should be processed separately"
        )

    if not all(x == pf_per_series[0] for x in pf_per_series):
        raise MRtrixError(
            "input series have different partial fourier factors,",
            +"series should be processed separately",
        )

    if caller == "designer":
        print("... partial fourier factors: %s" % pf_per_series)
        print("... phase encoding directions: %s" % ped_per_series)
        dwi_metadata["pf"] = pf_per_series[0]
        dwi_metadata["pe_dir"] = ped_per_series[0]

    # get diffusion header info - check to make sure all values are valid for processing
    dwi_header = image.Header("%s/dwi.mif" % (app.SCRATCH_DIR))
    dwi_size = [int(s) for s in dwi_header.size()]
    grad = dwi_header.keyval()["dw_scheme"]
    grad = [line for line in grad]
    grad = [[float(f) for f in line] for line in grad]

    grad = np.array(grad)
    grad[:, -1] = grad[:, -1] / 1000

    # stride = dwi_header.strides()
    num_volumes = 1
    if len(dwi_size) == 4:
        num_volumes = dwi_size[3]

    dwi_ind_size = [i + [1] if len(i) == 3 else i for i in dwi_ind_size]

    nvols = [i[3] for i in dwi_ind_size]
    readoutlist = []
    for idx, i in enumerate(dwi_n_list):
        if len(dwi_n_list) == 1:
            tmpidxlist = range(0, num_volumes)
        else:
            tmpidxlist = range(sum(nvols[: idx + 1]), sum(nvols[: idx + 1]) + nvols[idx + 1])
        idxlist.append(",".join(str(i) for i in tmpidxlist))
        telist.append([te_per_series[idx]] * nvols[idx + 1])
        bshapelist.append([bshape_per_series[idx]] * nvols[idx + 1])
        readoutlist.append([readout_per_series[idx]] * nvols[idx + 1])

    telist = [item for sublist in telist for item in sublist]
    bshapelist = [item for sublist in bshapelist for item in sublist]
    readoutlist = [item for sublist in readoutlist for item in sublist]

    if telist_input is not None:
        telist = np.hstack([np.loadtxt(i) for i in telist_input])
    if bshapelist_input is not None:
        bshapelist = np.hstack([np.loadtxt(i) for i in bshapelist_input])

    dwi_metadata["idxlist"] = idxlist
    dwi_metadata["echo_time_per_volume"] = np.array(telist)
    dwi_metadata["bshape_per_volume"] = np.array(bshapelist)
    dwi_metadata["readout_time"] = np.array(readoutlist)
    dwi_metadata["grad"] = grad

    if grad is None:
        raise MRtrixError("No diffusion gradient table found")
    if not len(grad) == num_volumes:
        raise MRtrixError(
            "Number of lines in gradient table (%s) does not match input image (%s volumes); check your input data"
            % (str(len(grad)), str(num_volumes))
        )

    run.command(
        'mrconvert -strides "%s" -json_export "%s/working.json" "%s/dwi.mif" "%s/working.mif"'
        % (stride, app.SCRATCH_DIR, app.SCRATCH_DIR, app.SCRATCH_DIR),
        show=False,
    )


def create_shell_table(dwi_metadata):
    from designer2.smi import SMI

    bvals = dwi_metadata["grad"][:, -1]
    bvecs = dwi_metadata["grad"][:, :-1]

    bshape = dwi_metadata["bshape_per_volume"]
    echo_time = dwi_metadata["echo_time_per_volume"]
    smi = SMI(bval=bvals, bvec=bvecs, beta=bshape)

    if max(echo_time) < 1:
        echo_time *= 1000

    smi.set_bshape(bshape)
    smi.set_echotime(echo_time)

    return smi.group_dwi_in_shells_b_beta_te()
