# Software environment and optional input validation

SessionInfo_reviewed.txt records the analysis software environment. Authorized users may supply a private CSV checksum manifest (columns File and MD5) through MOFA_INPUT_MANIFEST. The manifest must list the seven required files described in data/README.md. Exact input identity is verified only when a manifest is supplied. Input structure is always checked. Do not commit any private data or manifests.
