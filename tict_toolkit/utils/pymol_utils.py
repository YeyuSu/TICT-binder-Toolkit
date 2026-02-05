"""
PyMOL utility functions
"""

import os
import json
import logging
import subprocess
import tempfile
from pathlib import Path
from typing import Optional, Dict, Any, List

logger = logging.getLogger(__name__)


def run_pymol_script(script_content: str, timeout: int = 300) -> Optional[Dict[str, Any]]:
    """
    Run a PyMOL script and return results
    
    Args:
        script_content: PyMOL script content as string
        timeout: Timeout in seconds
        
    Returns:
        Dictionary with results or None if failed
    """
    script_file = None
    temp_output = None
    
    try:
        # Create temporary output file
        temp_output = tempfile.NamedTemporaryFile(suffix='.json', delete=False)
        temp_output.close()
        
        # Write script to temporary file
        script_file = tempfile.NamedTemporaryFile(mode='w', suffix='.py', delete=False, encoding='utf-8')
        script_file.write(script_content)
        script_file.close()
        
        # Run PyMOL
        result = subprocess.run(
            ['pymol', '-c', script_file.name],
            capture_output=True,
            text=True,
            timeout=timeout
        )
        
        if result.returncode != 0:
            logger.error(f"PyMOL error: {result.stderr}")
            return None
        
        # Read results if output file exists
        if os.path.exists(temp_output.name):
            with open(temp_output.name, 'r') as f:
                return json.load(f)
        
        return None
        
    except subprocess.TimeoutExpired:
        logger.error(f"PyMOL timeout after {timeout} seconds")
        return None
    except Exception as e:
        logger.error(f"Error running PyMOL script: {e}")
        return None
    finally:
        # Cleanup
        if script_file and os.path.exists(script_file.name):
            os.unlink(script_file.name)
        if temp_output and os.path.exists(temp_output.name):
            os.unlink(temp_output.name)


def check_pymol_available() -> bool:
    """
    Check if PyMOL is available in the system
    
    Returns:
        True if PyMOL is available, False otherwise
    """
    try:
        result = subprocess.run(
            ['pymol', '-c', '-Q'],
            capture_output=True,
            text=True,
            timeout=5
        )
        return True
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return False
    except Exception:
        return False

